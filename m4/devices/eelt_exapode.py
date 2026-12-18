"""
Author(s)
---------
- Pietro Ferraiuolo: written in 2025
- GitHub Copilot: revised in 2026

Description
-----------
OTT adapter for the EELT M4 hexapod Knowledge System.

The integration point in M4 is intentionally small and mirrors
[`FakeM4Exapode`](m4/simulator/fake_m4_exapode.py): only position read/write in
millimetres, plus metre helpers used by the optical simulator. The control path
implemented here is derived from the console application shipped in
`EELT-Console`, but the GUI is not reused: M4 talks directly to the KS through
ZMQ multipart messages and protobuf-compatible binary payloads.

The module also provides `NyasmithSwitcher`, the adapter for the KS Nasmyth
switching mechanism (`ks:sm` topics), which selects one of the pre-set focal
stations in `NasmythPosition`.
"""

from __future__ import annotations

import logging as _logging
import math as _math
import struct as _struct
import time as _time
from contextlib import contextmanager as _ctm
from dataclasses import dataclass as _dataclass
from enum import IntEnum as _IntEnum
from enum import IntFlag as _IntFlag

import numpy as _np
import zmq as _zmq

_logger = _logging.getLogger(__name__)

_WIRE_VARINT = 0
_WIRE_64BIT = 1
_WIRE_LENGTH_DELIMITED = 2
_WIRE_32BIT = 5

_DEFAULT_FILTER_VERSION = 17

_TOPIC_HASHES = {
    "ks:hp:mirror_pos": 1904128233,
    "ks:hp:setpoint_dof": -248262858,
    "ks:hp:loop": -684421844,
    "ks:hp:stop_motion": 532458397,
    "ks:acknowledge_error": 129238901,
    "ks:sm:pos": 1956015431,
    "ks:sm:setpoint_dof": 1195989849,
    "ks:sm:loop": 783282669,
    "ks:sm:stop_motion": 687566349,
    "ks:hp:global_health": 1701507525,
    "ks:sm:global_health": 2085853321,
}

_TYPE_HASHES = {
    "ks:hp:mirror_pos": 1262788061, # 849988993,
    "ks:hp:setpoint_dof": 1485496452,
    "ks:hp:loop": -1745619774, # 1816247398,
    "ks:hp:stop_motion": 2092280555,
    "ks:acknowledge_error": -1555128981,
    "ks:sm:pos": -1188135038,
    "ks:sm:setpoint_dof": 1527609140,
    "ks:sm:loop": -2099013606, #1462853566,
    "ks:sm:stop_motion": 1758558376,
    "ks:hp:global_health": 378666763,
    "ks:sm:global_health": 152551647,
}

_HP_COMMAND_TOPICS = (
    "ks:hp:setpoint_dof",
    "ks:hp:loop",
    "ks:hp:stop_motion",
    "ks:acknowledge_error",
)

_SM_COMMAND_TOPICS = (
    "ks:sm:setpoint_dof",
    "ks:sm:loop",
    "ks:sm:stop_motion",
    "ks:acknowledge_error",
)


class NasmythPosition(_IntEnum):
    """Admissible Nasmyth switcher positions (``NSPosition`` in ``m4ks.proto``)."""

    UNKNOWN_POS = 0
    NAS_A = 1
    NAS_B = 2
    PARK = 3


class GroupStatus(_IntFlag):
    """
    Group status bitfield (``hp_health`` / ``sm_health`` in ``global_health``).

    Bit order matches the "group status" list of the EELT console
    (``CreateHpStatus`` / ``CreateSmStatus`` in ``frmMain.cs``).
    """

    STOPPING = 1 << 0
    MOVING = 1 << 1
    ERROR_STOP = 1 << 2
    HOMING = 1 << 3
    DISABLED = 1 << 4
    STANDBY = 1 << 5
    TEST_MOVE = 1 << 6
    SIMULATION = 1 << 7
    ERROR = 1 << 8


class AxisStatus(_IntFlag):
    """
    Per-axis drive status bitfield (``hp_act_status`` / ``sm_status``).

    Bit order matches the axis status lists of the EELT console
    (``CreateHpLegStatus`` / ``CreateSmAxisStatus`` in ``frmMain.cs``).
    """

    READY_TO_SWITCH_ON = 1 << 0
    SWITCHED_ON = 1 << 1
    OPERATION_ENABLE = 1 << 2
    FAULT = 1 << 3
    VOLTAGE_ENABLE = 1 << 4
    QUICK_STOP = 1 << 5
    SWITCH_ON_DISABLED = 1 << 6
    WARNING = 1 << 7
    MANUFACTURER = 1 << 8
    REMOTE = 1 << 9
    TARGET_REACHED = 1 << 10
    INTERNAL_LIMIT_ACTIVE = 1 << 11
    DRIVE_FOLLOWS_CMD = 1 << 12
    FOLLOWING_ERROR = 1 << 13
    DECELERATING = 1 << 14
    ACCELERATING = 1 << 15
    CONSTANT_VELOCITY = 1 << 16
    HOMING = 1 << 17
    SYNCHRONIZED_MOTION = 1 << 18
    CONTINUOUS_MOTION = 1 << 19
    DISCRETE_MOTION = 1 << 20
    STAND_STILL = 1 << 21
    STOPPING = 1 << 22
    DISABLED = 1 << 23
    ERROR_STOP = 1 << 24
    BUSY = 1 << 25
    NEG_LIMIT_SWITCH = 1 << 26
    POS_LIMIT_SWITCH = 1 << 27
    HOME_SWITCH = 1 << 28
    INTERLOCK = 1 << 29


#: Group flags meaning that a motion is still in progress.
_GROUP_BUSY_FLAGS = (
    GroupStatus.MOVING
    | GroupStatus.STOPPING
    | GroupStatus.HOMING
    | GroupStatus.TEST_MOVE
)
#: Group flags meaning that the device is in error.
_GROUP_ERROR_FLAGS = GroupStatus.ERROR_STOP | GroupStatus.ERROR
#: Nominal publish period [s] of the telemetry topics read here, from the
#: ``rate_hz`` values of the KS configuration (``KSController Configuration.yaml``).
_TOPIC_PERIODS = {
    "ks:hp:mirror_pos": 0.1,
    "ks:hp:global_health": 0.1,
    "ks:sm:pos": 10.0,
    "ks:sm:global_health": 0.1,
}
#: A cached sample is reported as stale when older than
#: ``_STALE_FACTOR * period + _STALE_MARGIN`` seconds.
_STALE_FACTOR = 2.0
_STALE_MARGIN = 0.5


def _stale_after(topic: str) -> float:
    """Age [s] after which a sample of ``topic`` is considered stale."""
    return _STALE_FACTOR * _TOPIC_PERIODS.get(topic, 1.0) + _STALE_MARGIN


@_dataclass(frozen=True)
class _Sample:
    """Metadata of the last accepted sample of a telemetry topic."""

    #: KS publish time [s since 1970] from the header, None if unavailable.
    timestamp: float | None
    #: KS per-topic sample sequence number from the header, None if unavailable.
    sample_seq: int | None
    #: Local ``time.monotonic()`` of the poll that received the sample.
    received: float
    #: Index of the local poll that received the sample.
    poll: int


def _is_published_after(sample: _Sample, reference: _Sample | None) -> bool:
    """
    Whether ``sample`` was published no earlier than ``reference``.

    KS timestamps are compared when both are available: they come from the same
    KS clock, so no clock synchronisation with this host is needed. Otherwise
    the sample must have been received in a later poll than the reference
    (a poll counter is used, as clock reads may tie on coarse clocks). The
    fallback is conservative: a later poll does not strictly guarantee a later
    publish, but a same-poll sample is never trusted.
    """
    if reference is None:
        return True
    if sample.timestamp is not None and reference.timestamp is not None:
        return sample.timestamp >= reference.timestamp
    return sample.poll > reference.poll


def _encode_varint(value: int) -> bytes:
    if value < 0:
        value &= (1 << 64) - 1

    encoded = bytearray()
    while True:
        next_byte = value & 0x7F
        value >>= 7
        if value:
            encoded.append(next_byte | 0x80)
        else:
            encoded.append(next_byte)
            return bytes(encoded)


def _decode_varint(buffer: bytes, offset: int) -> tuple[int, int]:
    value = 0
    shift = 0
    while True:
        if offset >= len(buffer):
            raise ValueError("Unexpected end of protobuf buffer")

        next_byte = buffer[offset]
        offset += 1
        value |= (next_byte & 0x7F) << shift

        if not (next_byte & 0x80):
            return value, offset

        shift += 7
        if shift > 63:
            raise ValueError("Invalid protobuf varint")


def _encode_key(field_number: int, wire_type: int) -> bytes:
    return _encode_varint((field_number << 3) | wire_type)


def _encode_sint64(value: int) -> bytes:
    zigzag = (value << 1) ^ (value >> 63)
    return _encode_varint(zigzag)


def _build_filter_frame(topic_hash: int, filter_version: int) -> bytes:
    return _struct.pack(">i", int(topic_hash)) + b"\x00\x00" + bytes([filter_version]) + b"\x00"


def _build_header_frame(
    *,
    topic_hash: int,
    type_hash: int,
    sample_seq: int,
    timestamp: float | None = None,
) -> bytes:
    now = _time.time() if timestamp is None else float(timestamp)
    header = bytearray()
    header.extend(_encode_key(1, _WIRE_64BIT))
    header.extend(_struct.pack("<d", now))
    header.extend(_encode_key(2, _WIRE_VARINT))
    header.extend(_encode_varint(int(topic_hash)))
    header.extend(_encode_key(3, _WIRE_VARINT))
    header.extend(_encode_varint(int(sample_seq)))
    header.extend(_encode_key(4, _WIRE_VARINT))
    header.extend(_encode_varint(int(type_hash)))
    header.extend(_encode_key(11, _WIRE_VARINT))
    header.extend(_encode_varint(0))
    header.extend(_encode_key(12, _WIRE_VARINT))
    header.extend(_encode_sint64(0))
    return bytes(header)


def _encode_packed_doubles(field_number: int, values) -> bytes:
    packed = _np.asarray(values, dtype=float)
    if packed.shape != (6,):
        raise ValueError("Hexapod payloads require six values")

    payload = _struct.pack("<6d", *packed.tolist())
    return _encode_key(field_number, _WIRE_LENGTH_DELIMITED) + _encode_varint(len(payload)) + payload


def _encode_bool(field_number: int, value: bool) -> bytes:
    return _encode_key(field_number, _WIRE_VARINT) + _encode_varint(int(bool(value)))


def _extract_packed_doubles(payload: bytes, field_number: int) -> _np.ndarray:
    offset = 0
    while offset < len(payload):
        key, offset = _decode_varint(payload, offset)
        current_field = key >> 3
        wire_type = key & 0x07

        if wire_type == _WIRE_VARINT:
            _, offset = _decode_varint(payload, offset)
            continue

        if wire_type == _WIRE_64BIT:
            offset += 8
            continue

        if wire_type == _WIRE_32BIT:
            offset += 4
            continue

        if wire_type != _WIRE_LENGTH_DELIMITED:
            raise ValueError(f"Unsupported protobuf wire type {wire_type}")

        size, offset = _decode_varint(payload, offset)
        data = payload[offset : offset + size]
        offset += size

        if current_field != field_number:
            continue

        if len(data) != 48:
            raise ValueError("Expected six packed doubles")

        return _np.frombuffer(data, dtype="<f8").copy()

    raise ValueError(f"Field {field_number} not found in payload")


def _extract_scalar_fields(payload: bytes) -> dict[int, int | float | bytes]:
    """
    Decode the top-level fields of a protobuf payload.

    Varint fields are returned as ``int``, 64-bit fields as little-endian
    ``double``, 32-bit and length-delimited fields as raw ``bytes``. When a field
    number is repeated, the last occurrence wins (protobuf semantics for scalars).
    """
    fields: dict[int, int | float | bytes] = {}
    offset = 0
    while offset < len(payload):
        key, offset = _decode_varint(payload, offset)
        field_number = key >> 3
        wire_type = key & 0x07

        if wire_type == _WIRE_VARINT:
            value, offset = _decode_varint(payload, offset)
        elif wire_type == _WIRE_64BIT:
            if offset + 8 > len(payload):
                raise ValueError("Unexpected end of protobuf buffer")
            (value,) = _struct.unpack_from("<d", payload, offset)
            offset += 8
        elif wire_type == _WIRE_32BIT:
            if offset + 4 > len(payload):
                raise ValueError("Unexpected end of protobuf buffer")
            value = payload[offset : offset + 4]
            offset += 4
        elif wire_type == _WIRE_LENGTH_DELIMITED:
            size, offset = _decode_varint(payload, offset)
            if offset + size > len(payload):
                raise ValueError("Unexpected end of protobuf buffer")
            value = payload[offset : offset + size]
            offset += size
        else:
            raise ValueError(f"Unsupported protobuf wire type {wire_type}")

        fields[field_number] = value
    return fields


def _extract_fixed32_fields(payload: bytes) -> dict[int, list[int]]:
    """
    Collect every unsigned fixed32 value of a protobuf payload, by field number.

    Both packed (length-delimited) and unpacked (32-bit wire type) encodings are
    accepted, so ``repeated fixed32`` and ``required fixed32`` fields are handled
    alike. Other wire types are skipped.
    """
    fields: dict[int, list[int]] = {}
    offset = 0
    while offset < len(payload):
        key, offset = _decode_varint(payload, offset)
        field_number = key >> 3
        wire_type = key & 0x07

        if wire_type == _WIRE_VARINT:
            _, offset = _decode_varint(payload, offset)
        elif wire_type == _WIRE_64BIT:
            if offset + 8 > len(payload):
                raise ValueError("Unexpected end of protobuf buffer")
            offset += 8
        elif wire_type == _WIRE_32BIT:
            if offset + 4 > len(payload):
                raise ValueError("Unexpected end of protobuf buffer")
            (value,) = _struct.unpack_from("<I", payload, offset)
            fields.setdefault(field_number, []).append(value)
            offset += 4
        elif wire_type == _WIRE_LENGTH_DELIMITED:
            size, offset = _decode_varint(payload, offset)
            if offset + size > len(payload):
                raise ValueError("Unexpected end of protobuf buffer")
            if size % 4:
                raise ValueError(f"Field {field_number} is not packed fixed32")
            values = _struct.unpack_from(f"<{size // 4}I", payload, offset)
            fields.setdefault(field_number, []).extend(values)
            offset += size
        else:
            raise ValueError(f"Unsupported protobuf wire type {wire_type}")
    return fields


def _to_int32(value: int) -> int:
    value &= 0xFFFFFFFF
    return value - (1 << 32) if value >= (1 << 31) else value


def _decode_header(filter_frame: bytes, header: bytes) -> tuple[float | None, int | None]:
    """
    Extract ``(timestamp, sample_seq)`` from a KS header frame.

    The header follows ``Header`` in ``metadata.proto``: 1 ``timestamp``
    (double, s since 1970), 2 ``topicId``, 3 ``sampleSeq``, 4 ``typeHash``.
    An unparseable header yields ``(None, None)`` so that the payload can still
    be used. A ``topicId`` that differs from the filter frame raises
    ``ValueError``, as the EELT console rejects such packets too.
    """
    try:
        fields = _extract_scalar_fields(header)
    except ValueError:
        return None, None

    topic_id = fields.get(2)
    if isinstance(topic_id, int) and len(filter_frame) >= 4:
        expected = _struct.unpack(">i", filter_frame[:4])[0]
        if _to_int32(topic_id) != expected:
            raise ValueError("Header topicId does not match the filter frame")

    timestamp = fields.get(1)
    if not isinstance(timestamp, float) or not (
        _math.isfinite(timestamp) and timestamp > 0
    ):
        timestamp = None
    sample_seq = fields.get(3)
    sample_seq = _to_int32(sample_seq) if isinstance(sample_seq, int) else None
    return timestamp, sample_seq


def _as_nasmyth_position(position) -> NasmythPosition:
    if isinstance(position, str):
        try:
            return NasmythPosition[position.strip().upper()]
        except KeyError:
            raise ValueError(f"Unknown Nasmyth position '{position}'") from None
    try:
        return NasmythPosition(int(position))
    except (TypeError, ValueError):
        raise ValueError(f"Unknown Nasmyth position '{position}'") from None


def _as_position(values, *, name: str) -> _np.ndarray:
    position = _np.asarray(values, dtype=float)
    if position.shape != (6,):
        raise ValueError(f"{name} must contain six values")
    return position


class _KsDeviceMixin:
    """
    Shared KS plumbing: command publishing, telemetry polling and group status.

    Subclasses must create ``self._sub`` / ``self._pub``, call
    :meth:`_init_ks_state`, subscribe to ``self._position_filter`` and
    ``self._health_filter`` and implement :meth:`_decode_telemetry`.
    """

    _device_name = "KS device"
    _default_motion_timeout = 120.0

    def _init_ks_state(
        self, position_topic: str, health_topic: str, command_topics
    ) -> None:
        self._topic_sample_seq: dict[str, int] = {
            topic: 0 for topic in command_topics
        }
        self._topic_by_filter: dict[bytes, str] = {}
        self._samples: dict[bytes, _Sample] = {}
        self._poll_count = 0
        self._position_filter = self._register_topic(position_topic)
        self._health_filter = self._register_topic(health_topic)
        self._group_status = GroupStatus(0)
        self._motion_end_sample: _Sample | None = None

    def _register_topic(self, topic: str) -> bytes:
        topic_filter = _build_filter_frame(_TOPIC_HASHES[topic], self.filter_version)
        self._topic_by_filter[topic_filter] = topic
        return topic_filter

    # ---------------------------------------------------------------- status

    def getGroupStatus(self) -> GroupStatus:
        """
        Gets the group status flags published in ``global_health``.

        Returns
        -------
        status: GroupStatus
            Bitfield of :class:`GroupStatus` flags, e.g.
            ``GroupStatus.MOVING`` or ``GroupStatus.STANDBY``. Check a flag
            with ``GroupStatus.MOVING in status``. ``GroupStatus(0)`` is
            returned if no ``global_health`` sample was received yet.
        """
        self._refresh(self._health_filter)
        return self._group_status

    def isMoving(self) -> bool:
        """
        Whether a motion is in progress, i.e. any of ``MOVING``, ``STOPPING``,
        ``HOMING`` or ``TEST_MOVE`` is set in the group status.
        """
        return bool(self.getGroupStatus() & _GROUP_BUSY_FLAGS)

    def getTelemetryInfo(self) -> dict[str, dict]:
        """
        Gets freshness information on the last sample of each telemetry topic.

        Returns
        -------
        info: dict
            One entry per topic (e.g. ``"ks:hp:mirror_pos"``) with keys:

            - ``timestamp``: KS publish time [s since 1970], ``None`` if the
              header carried none. ``time.time() - timestamp`` is the sample
              age only if the KS and this host clocks are synchronised.
            - ``sample_seq``: KS sample sequence number, ``None`` if unknown.
            - ``received_ago``: seconds since the sample was received here.
            - ``stale``: whether ``received_ago`` exceeds the expected publish
              period of the topic (with margin).

            All values are ``None`` (``stale`` True) for topics never received.
        """
        self._poll_telemetry()
        now = _time.monotonic()
        info: dict[str, dict] = {}
        for topic_filter, topic in self._topic_by_filter.items():
            sample = self._samples.get(topic_filter)
            if sample is None:
                info[topic] = {
                    "timestamp": None,
                    "sample_seq": None,
                    "received_ago": None,
                    "stale": True,
                }
                continue
            received_ago = now - sample.received
            info[topic] = {
                "timestamp": sample.timestamp,
                "sample_seq": sample.sample_seq,
                "received_ago": received_ago,
                "stale": received_ago > _stale_after(topic),
            }
        return info

    def waitForMotionEnd(
        self,
        timeout: float | None = None,
        *,
        start_timeout: float = 2.0,
        poll_interval: float = 0.1,
    ) -> GroupStatus:
        """
        Blocks until the commanded motion is over.

        Since the KS may not have processed the command yet when this is
        called, the motion is considered over only once a fresh
        ``global_health`` sample shows no busy flag *after* a busy flag was seen,
        or after ``start_timeout`` seconds without any motion being detected
        (e.g. the target equals the current position).

        Parameters
        ----------
        timeout: float, optional
            Maximum waiting time [s]. Defaults to the device-specific
            ``_default_motion_timeout``.
        start_timeout: float, optional
            Time [s] allowed for the motion to start before assuming no motion
            is needed.
        poll_interval: float, optional
            Telemetry polling period [s].

        Returns
        -------
        status: GroupStatus
            The group status at the end of the motion (typically
            ``GroupStatus.STANDBY``).

        Raises
        ------
        RuntimeError
            If ``ERROR`` or ``ERROR_STOP`` is set in the group status.
        TimeoutError
            If the motion does not end within ``timeout``.
        """
        timeout = self._default_motion_timeout if timeout is None else float(timeout)
        t0 = _time.monotonic()
        seen_busy = False
        self._motion_end_sample = None
        while True:
            self._poll_telemetry()
            now = _time.monotonic()
            sample = self._samples.get(self._health_filter)
            received = None if sample is None else sample.received
            if received is not None and received >= t0:
                status = self._group_status
                if status & _GROUP_ERROR_FLAGS:
                    raise RuntimeError(
                        f"{self._device_name} in error: {status!r}"
                    )
                if status & _GROUP_BUSY_FLAGS:
                    seen_busy = True
                elif seen_busy or now - t0 >= start_timeout:
                    if not seen_busy:
                        _logger.warning(
                            "%s: no motion detected within %.1f s",
                            self._device_name,
                            start_timeout,
                        )
                    self._motion_end_sample = sample
                    return status
            if now - t0 >= timeout:
                if received is None or received < t0:
                    detail = "no global_health telemetry received"
                else:
                    detail = f"last status {self._group_status!r}"
                raise TimeoutError(
                    f"{self._device_name}: motion not completed within "
                    f"{timeout:.1f} s ({detail})"
                )
            _time.sleep(poll_interval)

    # -------------------------------------------------------------- internals

    def _poll_telemetry(self) -> set[bytes]:
        """Drain the subscriber, decode the latest sample of each topic."""
        latest: dict[bytes, list[bytes]] = {}
        while True:
            try:
                frames = self._sub.recv_multipart(flags=_zmq.NOBLOCK)
            except _zmq.Again:
                break
            latest[frames[0] if frames else b""] = frames

        updated: set[bytes] = set()
        now = _time.monotonic()
        self._poll_count += 1
        for topic_filter, frames in latest.items():
            try:
                if len(frames) == 3:
                    timestamp, sample_seq = _decode_header(frames[0], frames[1])
                else:
                    timestamp, sample_seq = None, None
                self._decode_telemetry(frames)
            except ValueError as exc:
                _logger.warning("Invalid KS telemetry sample: %s", exc)
                continue
            self._samples[topic_filter] = _Sample(
                timestamp, sample_seq, now, self._poll_count
            )
            updated.add(topic_filter)
        return updated

    def _refresh(self, topic_filter: bytes) -> None:
        self._poll_telemetry()
        topic = self._topic_by_filter[topic_filter]
        sample = self._samples.get(topic_filter)
        if sample is None or _time.monotonic() - sample.received > _stale_after(topic):
            _logger.warning(
                "No recent %s sample received. Reading last stored value.", topic
            )

    def _waitForPositionAfterMotion(
        self, timeout: float | None = None, poll_interval: float = 0.1
    ) -> bool:
        """
        Block until a position sample published after the end of the last
        motion (as detected by :meth:`waitForMotionEnd`) is received.

        Without this, the position read right after the motion may predate it,
        notably for ``sm_pos`` which the KS publishes only every 10 s.

        The motion itself already succeeded at this point, so a missing fresh
        sample (e.g. telemetry hiccup or a KS clock step) does not raise: a
        warning is logged and False is returned, leaving the last stored
        position in place.
        """
        topic = self._topic_by_filter[self._position_filter]
        timeout = 2 * _stale_after(topic) if timeout is None else float(timeout)
        t0 = _time.monotonic()
        while True:
            self._poll_telemetry()
            sample = self._samples.get(self._position_filter)
            if sample is not None and _is_published_after(
                sample, self._motion_end_sample
            ):
                return True
            if _time.monotonic() - t0 >= timeout:
                _logger.warning(
                    "%s: no %s sample published after the end of the motion "
                    "within %.1f s. Returning the last stored position.",
                    self._device_name,
                    topic,
                    timeout,
                )
                return False
            _time.sleep(poll_interval)

    def _decode_telemetry(self, frames: list[bytes]) -> None:
        raise NotImplementedError

    def _send_command(self, topic: str, payload: bytes) -> None:
        topic_hash = _TOPIC_HASHES[topic]
        type_hash = _TYPE_HASHES[topic]
        sample_seq = self._next_sample_seq(topic)
        frames = [
            _build_filter_frame(topic_hash, self.filter_version),
            _build_header_frame(
                topic_hash=topic_hash,
                type_hash=type_hash,
                sample_seq=sample_seq,
            ),
            payload,
        ]
        self._pub.send_multipart(frames)

    def _next_sample_seq(self, topic: str) -> int:
        sample_seq = self._topic_sample_seq[topic] + 1
        self._topic_sample_seq[topic] = sample_seq
        return sample_seq


class M4Hexapode(_KsDeviceMixin):
    """OTT-facing adapter for the EELT M4 hexapod."""

    _device_name = "M4 hexapode"
    _default_motion_timeout = 120.0

    def __init__(
        self,
        sub_ip: str,
        sub_port: int,
        pub_port: int,
        *,
        filter_version: int = _DEFAULT_FILTER_VERSION,
    ) -> None:
        self.sub_ip = sub_ip
        self.sub_port = sub_port
        self.pub_port = pub_port
        self.filter_version = int(filter_version)

        self._position = _np.zeros(6)
        self._axis_status = tuple(AxisStatus(0) for _ in range(6))
        self._init_ks_state(
            "ks:hp:mirror_pos", "ks:hp:global_health", _HP_COMMAND_TOPICS
        )
        self._mirror_pos_filter = self._position_filter

        self._context = _zmq.Context()
        self._sub = self._context.socket(_zmq.SUB)
        self._pub = self._context.socket(_zmq.PUB)

        self._sub.connect(f"tcp://{self.sub_ip}:{self.sub_port}")
        self._sub.setsockopt(_zmq.SUBSCRIBE, self._mirror_pos_filter)
        self._sub.setsockopt(_zmq.SUBSCRIBE, self._health_filter)

        self._pub.bind(f"tcp://*:{self.pub_port}")

        self._loop_enabled = False


    def getPosition(self) -> _np.ndarray:
        """
        Gets the hexapod absolute actuators position. The returned position array
        is composed as:
        
        ```python
            (tx, ty, tz, rx, ry, rz)
        ```
        
        where Translation (tx,ty,tz) is in millimeters and Rotation (rx,ry,rz)
        in arcseconds.

        Returns
        -------
        position: ArrayLike
            The current position of the hexapod actuators after sending the 
            command.
        """
        self._refresh(self._mirror_pos_filter)
        return self._position.copy()

    def getAxisStatus(self) -> tuple[AxisStatus, ...]:
        """
        Gets the drive status of the six hexapod legs (``hp_act_status``).

        Returns
        -------
        status: tuple[AxisStatus, ...]
            One :class:`AxisStatus` bitfield per leg.
        """
        self._refresh(self._health_filter)
        return self._axis_status

    def setPosition(
        self,
        absolute_position: _np.ndarray,
        *,
        wait: bool = True,
        timeout: float | None = None,
    ) -> _np.ndarray:
        """
        Set the hexapod absolute actuators position. The command is composed as:

        ```python
            (tx, ty, tz, rx, ry, rz)
        ```

        where Translation (tx,ty,tz) is in millimeters and Rotation (rx,ry,rz)
        in arcseconds.

        Parameters
        ----------
        absolute_position: ArrayLike
            The target position for the hexapod actuators, specified as a list 
            or array of six values corresponding to (tx, ty, tz, rx, ry, rz). 
            Translation values should be in millimeters and rotation values in 
            arcseconds.
        wait: bool, optional
            If True, block until the motion is over (see
            :meth:`waitForMotionEnd`) and until a ``mirror_pos`` sample
            published after it is received. Default True.
        timeout: float, optional
            Maximum waiting time [s] when ``wait`` is True.

        Returns
        -------
        position: ArrayLike
            The current position of the hexapod actuators after sending the 
            command.
        """
        cmd = absolute_position.copy()
        position_mm = _as_position(
            cmd, name="absolute_position"
        )
        position_mm[:3] *= 1e-3 # Conversion from millimeters to meters
        position_mm[3:] = _np.deg2rad(position_mm[3:]/3600) # Conversion from arcseconds to radians
        payload = _encode_packed_doubles(1, position_mm)
        self._send_command("ks:hp:setpoint_dof", payload)
        if wait:
            self.waitForMotionEnd(timeout)
            self._waitForPositionAfterMotion()
        if self.getGroupStatus() in (GroupStatus.ERROR, GroupStatus.ERROR_STOP):
            self.acknowledgeError()
            print("Hexapod encountered an error: acknowledged.")
            _logger.error("Hexapod encountered an error and was acknowledged.")
        return self.getPosition()

    # def getPositionInM(self) -> _np.ndarray:
    #     return self.getPosition() * 1e-3

    # def setPositionInM(self, absolute_position_in_m) -> _np.ndarray:
    #     """Set position with iunput in meters in meters."""
    #     return self.setPosition(
    #         _as_position(
    #             absolute_position_in_m, name="absolute_position_in_m"
    #         ) * 1e3) * 1e-3

    @_ctm
    def loopEnabled(self):
        """
        Context manager for loop enabled state.
        
        It switches the loop ON while in the context and switches it back OFF on
        exit.
        """
        try:
            self.setLoopEnabled(True)
            yield
        except Exception as ex:
            raise ex
        finally:
            self.setLoopEnabled(False)

    def isLoopEnabled(self) -> bool:
        """Returns the current loop enabled state."""
        return self._loop_enabled

    def setLoopEnabled(self, enabled: bool) -> None:
        self._send_command("ks:hp:loop", _encode_bool(1, enabled))
        self._loop_enabled = enabled

    def acknowledgeError(self) -> None:
        """Acknowledges any hexapod error."""
        self._send_command("ks:acknowledge_error", _encode_bool(1, False))

    def stop(self) -> None:
        """Halts the hexapod motion."""
        self._send_command("ks:hp:stop_motion", _encode_bool(1, False))

    def close(self) -> None:
        """
        Close the sockets and context to both the subscriber and publisher.
        """
        self._sub.close(linger=0)
        self._pub.close(linger=0)
        self._context.term()

    def _decode_telemetry(self, frames: list[bytes]) -> None:
        if len(frames) != 3:
            raise ValueError(f"Expected 3 frames, got {len(frames)}")

        if frames[0] == self._mirror_pos_filter:
            position = _extract_packed_doubles(frames[2], 1)
            position[:3] *= 1e3
            position[3:] = _np.rad2deg(position[3:]) * 3600
            self._position = position.copy()
        elif frames[0] == self._health_filter:
            fields = _extract_fixed32_fields(frames[2])
            act_status = fields.get(1, [])
            health = fields.get(2, [])
            if len(act_status) != 6:
                raise ValueError(
                    f"Expected 6 hp_act_status values, got {len(act_status)}"
                )
            if len(health) != 1:
                raise ValueError("Missing hp_health field")
            self._axis_status = tuple(AxisStatus(v) for v in act_status)
            self._group_status = GroupStatus(health[0])
        else:
            raise ValueError("Unexpected telemetry topic")


class NyasmithSwitcher(_KsDeviceMixin):
    """
    OTT-facing adapter for the EELT M4 Nasmyth switching mechanism (``ks:sm``).

    The switcher is a single rotational axis that can only be commanded to one of
    the pre-set focal stations listed in :class:`NasmythPosition`. Commands and
    telemetry travel through the same KS ZMQ channel used by
    :class:`M4Hexapode`.

    Note
    ----
    The KS subscribes to a single console publisher endpoint, so an
    ``M4Hexapode`` and a ``NyasmithSwitcher`` living in the same process cannot
    both bind ``pub_port``. In that case build the switcher with
    :meth:`fromHexapode`, which reuses the hexapod publisher.
    """

    _device_name = "Nasmyth switcher"
    _default_motion_timeout = 600.0

    def __init__(
        self,
        sub_ip: str,
        sub_port: int,
        pub_port: int,
        *,
        filter_version: int = _DEFAULT_FILTER_VERSION,
        _context: _zmq.Context | None = None,
        _pub: _zmq.Socket | None = None,
    ) -> None:
        self.sub_ip = sub_ip
        self.sub_port = sub_port
        self.pub_port = pub_port
        self.filter_version = int(filter_version)

        self._position = NasmythPosition.UNKNOWN_POS
        self._setpoint = NasmythPosition.UNKNOWN_POS
        self._position_deg = _np.nan
        self._setpoint_deg = _np.nan
        self._commanded_deg = _np.nan
        self._axis_status = AxisStatus(0)
        self._init_ks_state("ks:sm:pos", "ks:sm:global_health", _SM_COMMAND_TOPICS)
        self._sm_pos_filter = self._position_filter

        self._owns_pub = _pub is None
        self._owns_context = _context is None
        self._context = _zmq.Context() if _context is None else _context
        self._sub = self._context.socket(_zmq.SUB)
        self._sub.connect(f"tcp://{self.sub_ip}:{self.sub_port}")
        self._sub.setsockopt(_zmq.SUBSCRIBE, self._sm_pos_filter)
        self._sub.setsockopt(_zmq.SUBSCRIBE, self._health_filter)

        if _pub is None:
            self._pub = self._context.socket(_zmq.PUB)
            self._pub.bind(f"tcp://*:{self.pub_port}")
        else:
            self._pub = _pub

        self._loop_enabled = False

    @classmethod
    def fromHexapode(cls, hexapode: M4Hexapode) -> "NyasmithSwitcher":
        """
        Build a switcher sharing the ZMQ context and publisher of ``hexapode``.

        A dedicated subscriber is still opened towards the same KS endpoint.
        Closing the switcher leaves the shared publisher and context untouched:
        close the hexapode afterwards to release them.
        """
        return cls(
            hexapode.sub_ip,
            hexapode.sub_port,
            hexapode.pub_port,
            filter_version=hexapode.filter_version,
            _context=hexapode._context,
            _pub=hexapode._pub,
        )

    def getPosition(self) -> NasmythPosition:
        """
        Gets the actual position of the switching mechanism.

        Returns
        -------
        position: NasmythPosition
            One of the pre-set Nasmyth positions. If no telemetry has been
            received yet, ``NasmythPosition.UNKNOWN_POS`` is returned.
        """
        self._update()
        return self._position

    def getPositionDeg(self) -> float:
        """
        Gets the actual angular position of the switching mechanism.

        Returns
        -------
        position: float
            Actual position in degrees (``nan`` if no telemetry was received).
        """
        self._update()
        return self._position_deg

    def getAxisStatus(self) -> AxisStatus:
        """
        Gets the drive status of the switching mechanism axis (``sm_status``).

        Returns
        -------
        status: AxisStatus
            Drive status bitfield.
        """
        self._refresh(self._health_filter)
        return self._axis_status

    def getStatus(self) -> dict:
        """
        Gets the full ``ks:sm:pos`` sample.

        Returns
        -------
        status: dict
            Keys: ``actual`` and ``setpoint`` (:class:`NasmythPosition`),
            ``actual_deg``, ``setpoint_deg`` and ``commanded_deg`` (degrees).
        """
        self._update()
        return {
            "actual": self._position,
            "setpoint": self._setpoint,
            "actual_deg": self._position_deg,
            "setpoint_deg": self._setpoint_deg,
            "commanded_deg": self._commanded_deg,
        }

    def setPosition(
        self,
        position: NasmythPosition | int | str,
        *,
        wait: bool = True,
        timeout: float | None = None,
    ) -> NasmythPosition:
        """
        Commands the switching mechanism to one of the pre-set positions.

        With ``wait=True`` (default) the call blocks until the motion is over
        (see :meth:`waitForMotionEnd`), then until an ``sm_pos`` sample
        published after the end of the motion is received, and logs a warning
        if that position differs from the target. Since the KS publishes
        ``sm_pos`` every 10 s, this adds up to ~10 s after the motion ends.
        With ``wait=False`` the returned value is the last position reported
        by the KS, not the target.

        Parameters
        ----------
        position: NasmythPosition | int | str
            Target station: ``NAS_A`` (1), ``NAS_B`` (2) or ``PARK`` (3).
            Strings are matched case-insensitively against the enum names.
        wait: bool, optional
            If True, block until the motion is over and its final position is
            reported. Default True.
        timeout: float, optional
            Maximum waiting time [s] when ``wait`` is True.

        Returns
        -------
        position: NasmythPosition
            The current position of the switching mechanism after sending the
            command.
        """
        target = _as_nasmyth_position(position)
        if target is NasmythPosition.UNKNOWN_POS:
            raise ValueError("UNKNOWN_POS is not a valid setpoint")
        self._send_command(
            "ks:sm:setpoint_dof",
            _encode_key(1, _WIRE_VARINT) + _encode_varint(int(target)),
        )
        if not wait:
            return self.getPosition()

        self.waitForMotionEnd(timeout)
        self._waitForPositionAfterMotion()
        if self.getGroupStatus() in (GroupStatus.ERROR, GroupStatus.ERROR_STOP):
            self.acknowledgeError()
            print("Nyasmith Switcher encountered an error: acknowledged.")
        reached = self.getPosition()
        if reached is not target:
            _logger.warning(
                "Nasmyth switcher motion ended at %s instead of %s",
                reached.name,
                target.name,
            )
        return reached

    @_ctm
    def loopEnabled(self):
        """
        Context manager for loop enabled state.

        It switches the loop ON while in the context and switches it back OFF on
        exit.
        """
        try:
            self.setLoopEnabled(True)
            yield
        finally:
            self.setLoopEnabled(False)

    def isLoopEnabled(self) -> bool:
        """Returns the current loop enabled state."""
        return self._loop_enabled

    def setLoopEnabled(self, enabled: bool) -> None:
        """Closes (``True``) or opens (``False``) the switching mechanism loop."""
        self._send_command("ks:sm:loop", _encode_bool(1, enabled))
        self._loop_enabled = enabled

    def acknowledgeError(self) -> None:
        """
        Acknowledges any KS error.

        The console's ``ks:sm:acknowledge_error`` topic has no registered hash,
        so the global ``ks:acknowledge_error`` topic is used, as for the
        hexapod.
        """
        self._send_command("ks:acknowledge_error", _encode_bool(1, False))

    def stop(self) -> None:
        """Halts the switching mechanism motion."""
        self._send_command("ks:sm:stop_motion", _encode_bool(1, False))

    def close(self) -> None:
        """
        Close the subscriber, and the publisher and context if not shared with
        an :class:`M4Hexapode`.
        """
        self._sub.close(linger=0)
        if self._owns_pub:
            self._pub.close(linger=0)
        if self._owns_context:
            self._context.term()

    def _update(self) -> None:
        self._refresh(self._sm_pos_filter)

    def _decode_telemetry(self, frames: list[bytes]) -> None:
        if len(frames) != 3:
            raise ValueError(f"Expected 3 frames, got {len(frames)}")

        if frames[0] == self._sm_pos_filter:
            self._decode_sm_pos(frames[2])
        elif frames[0] == self._health_filter:
            fields = _extract_fixed32_fields(frames[2])
            sm_status = fields.get(1, [])
            sm_health = fields.get(2, [])
            if len(sm_status) != 1 or len(sm_health) != 1:
                raise ValueError("Malformed sm_global_health sample")
            self._axis_status = AxisStatus(sm_status[0])
            self._group_status = GroupStatus(sm_health[0])
        else:
            raise ValueError("Unexpected telemetry topic")

    def _decode_sm_pos(self, payload: bytes) -> None:
        fields = _extract_scalar_fields(payload)
        try:
            actual = NasmythPosition(fields.get(1, 0))
            setpoint = NasmythPosition(fields.get(2, 0))
        except ValueError:
            raise ValueError("Invalid NSPosition value") from None
        decoded_deg = []
        for field_number in (3, 4, 5):
            value = fields.get(field_number, 0.0)
            if not isinstance(value, float):
                raise ValueError(f"Field {field_number} is not a double")
            decoded_deg.append(value)

        self._position = actual
        self._setpoint = setpoint
        self._position_deg, self._setpoint_deg, self._commanded_deg = decoded_deg
