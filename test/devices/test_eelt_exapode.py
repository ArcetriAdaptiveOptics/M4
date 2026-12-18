import itertools
import unittest
from unittest.mock import MagicMock, call, patch

import numpy as np
from numpy import testing

from m4.devices import eelt_exapode as exapode


class TestM4Hexapode(unittest.TestCase):
    @patch("m4.devices.eelt_exapode._time.time", return_value=1234.5)
    @patch("m4.devices.eelt_exapode._zmq.Context", unsafe=True)
    def test_set_position_sends_console_compatible_frames(
        self, context_mock, _
    ):
        sub_socket = MagicMock()
        pub_socket = MagicMock()
        sub_socket.recv_multipart.side_effect = exapode._zmq.Again()

        context = MagicMock()
        context.socket.side_effect = [sub_socket, pub_socket]
        context_mock.return_value = context

        device = exapode.M4Hexapode("192.168.125.132", 56000, 57000)
        returned = device.setPosition([0, 0, 1, 0, 0, 0], wait=False)

        sub_socket.connect.assert_called_once_with("tcp://192.168.125.132:56000")
        self.assertEqual(
            sub_socket.setsockopt.call_args_list,
            [
                call(exapode._zmq.SUBSCRIBE, device._mirror_pos_filter),
                call(exapode._zmq.SUBSCRIBE, device._health_filter),
            ],
        )
        pub_socket.bind.assert_called_once_with("tcp://*:57000")

        sent_frames = pub_socket.send_multipart.call_args.args[0]
        self.assertEqual(
            sent_frames[0],
            exapode._build_filter_frame(
                exapode._TOPIC_HASHES["ks:hp:setpoint_dof"], device.filter_version
            ),
        )
        self.assertEqual(
            sent_frames[1],
            exapode._build_header_frame(
                topic_hash=exapode._TOPIC_HASHES["ks:hp:setpoint_dof"],
                type_hash=exapode._TYPE_HASHES["ks:hp:setpoint_dof"],
                sample_seq=1,
                timestamp=1234.5,
            ),
        )
        testing.assert_allclose(
            exapode._extract_packed_doubles(sent_frames[2], 1),
            np.array([0, 0, 0.001, 0, 0, 0]),
        )
        testing.assert_allclose(returned, np.zeros(6))

    @patch("m4.devices.eelt_exapode._zmq.Context", unsafe=True)
    def test_get_position_decodes_latest_actuals(self, context_mock):
        sub_socket = MagicMock()
        pub_socket = MagicMock()

        context = MagicMock()
        context.socket.side_effect = [sub_socket, pub_socket]
        context_mock.return_value = context

        device = exapode.M4Hexapode("192.168.125.132", 56000, 57000)

        actual_m = np.array([0.001, -0.002, 0.003, 0.004, -0.005, 0.006])
        setpoint_m = np.zeros(6)
        frames = [
            device._mirror_pos_filter,
            b"header",
            exapode._encode_packed_doubles(1, actual_m)
            + exapode._encode_packed_doubles(2, setpoint_m),
        ]
        sub_socket.recv_multipart.side_effect = [frames, exapode._zmq.Again()]

        expected = np.concatenate(
            [actual_m[:3] * 1e3, np.rad2deg(actual_m[3:]) * 3600]
        )
        testing.assert_allclose(device.getPosition(), expected)


def _sm_pos_payload(actual, setpoint, actual_deg, setpoint_deg, commanded_deg):
    import struct

    payload = bytearray()
    payload += exapode._encode_key(1, exapode._WIRE_VARINT) + exapode._encode_varint(actual)
    payload += exapode._encode_key(2, exapode._WIRE_VARINT) + exapode._encode_varint(setpoint)
    for field, value in ((3, actual_deg), (4, setpoint_deg), (5, commanded_deg)):
        payload += exapode._encode_key(field, exapode._WIRE_64BIT) + struct.pack("<d", value)
    return bytes(payload)


class TestNyasmithSwitcher(unittest.TestCase):
    def _make(self, context_mock):
        sub_socket = MagicMock()
        pub_socket = MagicMock()
        sub_socket.recv_multipart.side_effect = exapode._zmq.Again()
        context = MagicMock()
        context.socket.side_effect = [sub_socket, pub_socket]
        context_mock.return_value = context
        device = exapode.NyasmithSwitcher("192.168.125.132", 56000, 57000)
        return device, sub_socket, pub_socket, context

    @patch("m4.devices.eelt_exapode._time.time", return_value=1234.5)
    @patch("m4.devices.eelt_exapode._zmq.Context", unsafe=True)
    def test_set_position_sends_console_compatible_frames(self, context_mock, _):
        device, sub_socket, pub_socket, _ = self._make(context_mock)

        returned = device.setPosition("nas_b", wait=False)

        sub_socket.connect.assert_called_once_with("tcp://192.168.125.132:56000")
        self.assertEqual(
            sub_socket.setsockopt.call_args_list,
            [
                call(exapode._zmq.SUBSCRIBE, device._sm_pos_filter),
                call(exapode._zmq.SUBSCRIBE, device._health_filter),
            ],
        )
        pub_socket.bind.assert_called_once_with("tcp://*:57000")

        frames = pub_socket.send_multipart.call_args.args[0]
        topic = "ks:sm:setpoint_dof"
        self.assertEqual(
            frames[0],
            exapode._build_filter_frame(
                exapode._TOPIC_HASHES[topic], device.filter_version
            ),
        )
        self.assertEqual(
            frames[1],
            exapode._build_header_frame(
                topic_hash=exapode._TOPIC_HASHES[topic],
                type_hash=exapode._TYPE_HASHES[topic],
                sample_seq=1,
                timestamp=1234.5,
            ),
        )
        self.assertEqual(frames[2], b"\x08\x02")
        self.assertIs(returned, exapode.NasmythPosition.UNKNOWN_POS)

    @patch("m4.devices.eelt_exapode._zmq.Context", unsafe=True)
    def test_set_position_rejects_invalid_targets(self, context_mock):
        device, _, pub_socket, _ = self._make(context_mock)
        for bad in (0, "UNKNOWN_POS", 4, -1, "foo", None):
            with self.assertRaises(ValueError):
                device.setPosition(bad)
        pub_socket.send_multipart.assert_not_called()

    @patch("m4.devices.eelt_exapode._zmq.Context", unsafe=True)
    def test_commands_payloads_and_sequence(self, context_mock):
        device, _, pub_socket, _ = self._make(context_mock)

        with device.loopEnabled():
            pass
        device.stop()
        device.acknowledgeError()

        sent = [c.args[0] for c in pub_socket.send_multipart.call_args_list]
        expected_topics = [
            "ks:sm:loop",
            "ks:sm:loop",
            "ks:sm:stop_motion",
            "ks:acknowledge_error",
        ]
        for frames, topic in zip(sent, expected_topics):
            self.assertEqual(
                frames[0],
                exapode._build_filter_frame(
                    exapode._TOPIC_HASHES[topic], device.filter_version
                ),
            )
        self.assertEqual([f[2] for f in sent], [b"\x08\x01", b"\x08\x00", b"\x08\x00", b"\x08\x00"])
        self.assertEqual(device._topic_sample_seq["ks:sm:loop"], 2)

    @patch("m4.devices.eelt_exapode._zmq.Context", unsafe=True)
    def test_get_status_decodes_latest_sm_pos(self, context_mock):
        device, sub_socket, _, _ = self._make(context_mock)
        old = [device._sm_pos_filter, b"h", _sm_pos_payload(3, 3, 1.0, 2.0, 3.0)]
        new = [device._sm_pos_filter, b"h", _sm_pos_payload(1, 2, 12.5, 90.0, 30.25)]
        sub_socket.recv_multipart.side_effect = [old, new, exapode._zmq.Again()]

        status = device.getStatus()

        self.assertIs(status["actual"], exapode.NasmythPosition.NAS_A)
        self.assertIs(status["setpoint"], exapode.NasmythPosition.NAS_B)
        self.assertEqual(
            (status["actual_deg"], status["setpoint_deg"], status["commanded_deg"]),
            (12.5, 90.0, 30.25),
        )

    @patch("m4.devices.eelt_exapode._zmq.Context", unsafe=True)
    def test_invalid_samples_keep_last_value(self, context_mock):
        device, sub_socket, _, _ = self._make(context_mock)
        good = [device._sm_pos_filter, b"h", _sm_pos_payload(2, 2, 5.0, 5.0, 5.0)]
        sub_socket.recv_multipart.side_effect = [good, exapode._zmq.Again()]
        self.assertIs(device.getPosition(), exapode.NasmythPosition.NAS_B)

        bad_samples = [
            [device._sm_pos_filter, b"h", _sm_pos_payload(9, 2, 0.0, 0.0, 0.0)],
            [device._sm_pos_filter, b"h", _sm_pos_payload(1, 2, 0.0, 0.0, 0.0)[:-3]],
            [b"wrong", b"h", _sm_pos_payload(1, 1, 0.0, 0.0, 0.0)],
            [device._sm_pos_filter, b"h"],
        ]
        for bad in bad_samples:
            sub_socket.recv_multipart.side_effect = [bad, exapode._zmq.Again()]
            self.assertIs(device.getPosition(), exapode.NasmythPosition.NAS_B)
        sub_socket.recv_multipart.side_effect = exapode._zmq.Again()
        self.assertEqual(device.getPositionDeg(), 5.0)

    @patch("m4.devices.eelt_exapode._zmq.Context", unsafe=True)
    def test_from_hexapode_shares_publisher(self, context_mock):
        hp_sub, hp_pub, sm_sub = MagicMock(), MagicMock(), MagicMock()
        context = MagicMock()
        context.socket.side_effect = [hp_sub, hp_pub, sm_sub]
        context_mock.return_value = context

        hexapode = exapode.M4Hexapode("10.0.0.1", 56000, 57000, filter_version=17)
        switcher = exapode.NyasmithSwitcher.fromHexapode(hexapode)

        self.assertIs(switcher._pub, hp_pub)
        self.assertIs(switcher._context, context)
        hp_pub.bind.assert_called_once_with("tcp://*:57000")
        sm_sub.connect.assert_called_once_with("tcp://10.0.0.1:56000")
        self.assertEqual(switcher.filter_version, 17)

        switcher.stop()
        self.assertEqual(
            hp_pub.send_multipart.call_args.args[0][0],
            exapode._build_filter_frame(exapode._TOPIC_HASHES["ks:sm:stop_motion"], 17),
        )

        switcher.close()
        sm_sub.close.assert_called_once_with(linger=0)
        hp_pub.close.assert_not_called()
        context.term.assert_not_called()


def _hp_health_payload(act_status, health):
    import struct

    packed = struct.pack("<6I", *act_status)
    return (
        exapode._encode_key(1, exapode._WIRE_LENGTH_DELIMITED)
        + exapode._encode_varint(len(packed))
        + packed
        + exapode._encode_key(2, exapode._WIRE_32BIT)
        + struct.pack("<I", health)
    )


def _sm_health_payload(sm_status, sm_health):
    import struct

    return (
        exapode._encode_key(1, exapode._WIRE_32BIT)
        + struct.pack("<I", sm_status)
        + exapode._encode_key(2, exapode._WIRE_32BIT)
        + struct.pack("<I", sm_health)
    )


class _FakeClock:
    """Deterministic replacement for time.monotonic / time.sleep."""

    def __init__(self):
        self.now = 100.0

    def monotonic(self):
        return self.now

    def sleep(self, dt):
        self.now += dt


GS = exapode.GroupStatus


class TestGroupStatus(unittest.TestCase):
    def _make(self, context_mock, cls=exapode.M4Hexapode):
        sub_socket, pub_socket = MagicMock(), MagicMock()
        sub_socket.recv_multipart.side_effect = exapode._zmq.Again()
        context = MagicMock()
        context.socket.side_effect = [sub_socket, pub_socket]
        context_mock.return_value = context
        return cls("192.168.125.132", 56000, 57000), sub_socket, pub_socket

    @patch("m4.devices.eelt_exapode._zmq.Context", unsafe=True)
    def test_hp_health_decoding_and_routing(self, context_mock):
        device, sub, _ = self._make(context_mock)
        pos = [device._mirror_pos_filter, b"h", exapode._encode_packed_doubles(1, [1e-3] * 6)]
        health = [
            device._health_filter,
            b"h",
            _hp_health_payload([1, 2, 4, 8, 16, 1 << 29], int(GS.MOVING | GS.SIMULATION)),
        ]
        sub.recv_multipart.side_effect = itertools.chain(
            [health, pos], itertools.repeat(exapode._zmq.Again())
        )

        status = device.getGroupStatus()
        self.assertIn(GS.MOVING, status)
        self.assertNotIn(GS.STANDBY, status)
        self.assertTrue(device.isMoving())
        # position was routed and cached by the same poll
        testing.assert_allclose(
            device.getPosition(), [1, 1, 1] + [np.rad2deg(1e-3) * 3600] * 3
        )
        axes = device.getAxisStatus()
        self.assertEqual(len(axes), 6)
        self.assertEqual(axes[2], exapode.AxisStatus.OPERATION_ENABLE)
        self.assertEqual(axes[5], exapode.AxisStatus.INTERLOCK)

    @patch("m4.devices.eelt_exapode._zmq.Context", unsafe=True)
    def test_sm_health_decoding(self, context_mock):
        device, sub, _ = self._make(context_mock, exapode.NyasmithSwitcher)
        health = [device._health_filter, b"h", _sm_health_payload(1 << 10, int(GS.STANDBY))]
        sub.recv_multipart.side_effect = itertools.chain(
            [health], itertools.repeat(exapode._zmq.Again())
        )
        self.assertEqual(device.getGroupStatus(), GS.STANDBY)
        self.assertFalse(device.isMoving())
        self.assertEqual(device.getAxisStatus(), exapode.AxisStatus.TARGET_REACHED)

    @patch("m4.devices.eelt_exapode._zmq.Context", unsafe=True)
    def test_malformed_health_keeps_last_status(self, context_mock):
        device, sub, _ = self._make(context_mock)
        good = [device._health_filter, b"h", _hp_health_payload([0] * 6, int(GS.STANDBY))]
        sub.recv_multipart.side_effect = [good, exapode._zmq.Again()]
        self.assertEqual(device.getGroupStatus(), GS.STANDBY)
        for payload in (
            _hp_health_payload([0] * 6, int(GS.MOVING))[:-2],  # truncated
            _sm_health_payload(0, int(GS.MOVING)),  # wrong shape for HP
            b"\x0a\x03abc",  # packed field not multiple of 4
        ):
            sub.recv_multipart.side_effect = [
                [device._health_filter, b"h", payload],
                exapode._zmq.Again(),
            ]
            self.assertEqual(device.getGroupStatus(), GS.STANDBY)

    def _feed(self, device, sub, statuses, make_payload):
        """Each poll delivers the next status (then repeats the last one)."""
        statuses = list(statuses)

        def recv(flags=0):
            if getattr(recv, "pending", False):
                recv.pending = False
                raise exapode._zmq.Again()
            recv.pending = True
            value = statuses.pop(0) if len(statuses) > 1 else statuses[0]
            return [device._health_filter, b"h", make_payload(int(value))]

        sub.recv_multipart.side_effect = recv

    def _run_wait(self, statuses, cls=exapode.M4Hexapode, **kwargs):
        clock = _FakeClock()
        with patch("m4.devices.eelt_exapode._zmq.Context", unsafe=True) as cm, patch(
            "m4.devices.eelt_exapode._time.monotonic", side_effect=clock.monotonic
        ), patch("m4.devices.eelt_exapode._time.sleep", side_effect=clock.sleep):
            device, sub, _ = self._make(cm, cls)
            if cls is exapode.M4Hexapode:
                make = lambda h: _hp_health_payload([0] * 6, h)
            else:
                make = lambda h: _sm_health_payload(0, h)
            self._feed(device, sub, statuses, make)
            t0 = clock.now
            result = device.waitForMotionEnd(**kwargs)
            return result, clock.now - t0

    def test_wait_returns_after_moving_then_standby(self):
        status, elapsed = self._run_wait(
            [GS.STANDBY, GS.MOVING, GS.MOVING, GS.STANDBY], poll_interval=0.1
        )
        self.assertEqual(status, GS.STANDBY)
        self.assertLess(elapsed, 1.0)  # did not need start_timeout

    def test_wait_ignores_stale_standby_until_start_timeout(self):
        status, elapsed = self._run_wait([GS.STANDBY], start_timeout=2.0, poll_interval=0.1)
        self.assertEqual(status, GS.STANDBY)
        self.assertGreaterEqual(elapsed, 2.0)

    def test_wait_sm_disabled_after_move(self):
        status, _ = self._run_wait(
            [GS.MOVING, GS.STOPPING, GS.DISABLED], cls=exapode.NyasmithSwitcher
        )
        self.assertEqual(status, GS.DISABLED)

    def test_wait_raises_on_error(self):
        with self.assertRaises(RuntimeError):
            self._run_wait([GS.MOVING, GS.ERROR_STOP | GS.STANDBY])

    def test_wait_times_out_while_moving(self):
        with self.assertRaises(TimeoutError):
            self._run_wait([GS.MOVING], timeout=3.0)

    def test_wait_times_out_without_telemetry(self):
        clock = _FakeClock()
        with patch("m4.devices.eelt_exapode._zmq.Context", unsafe=True) as cm, patch(
            "m4.devices.eelt_exapode._time.monotonic", side_effect=clock.monotonic
        ), patch("m4.devices.eelt_exapode._time.sleep", side_effect=clock.sleep):
            device, _, _ = self._make(cm)
            with self.assertRaisesRegex(TimeoutError, "no global_health"):
                device.waitForMotionEnd(timeout=1.0)

    @patch("m4.devices.eelt_exapode._zmq.Context", unsafe=True)
    def test_set_position_wait_flag(self, context_mock):
        device, _, pub = self._make(context_mock)
        with patch.object(
            device, "waitForMotionEnd", return_value=GS.STANDBY
        ) as w, patch.object(device, "_waitForPositionAfterMotion") as wp:
            device.setPosition([0] * 6, wait=False)
            w.assert_not_called()
            wp.assert_not_called()
            device.setPosition([0] * 6, wait=True, timeout=5.0)
            w.assert_called_once_with(5.0)
            wp.assert_called_once_with()
        self.assertEqual(pub.send_multipart.call_count, 2)

    @patch("m4.devices.eelt_exapode._zmq.Context", unsafe=True)
    def test_sm_set_position_wait_warns_on_wrong_station(self, context_mock):
        device, sub, _ = self._make(context_mock, exapode.NyasmithSwitcher)
        pos = [device._sm_pos_filter, b"h", _sm_pos_payload(3, 1, 0.0, 0.0, 0.0)]
        sub.recv_multipart.side_effect = itertools.chain(
            [pos], itertools.repeat(exapode._zmq.Again())
        )
        with patch.object(
            device, "waitForMotionEnd", return_value=GS.STANDBY
        ), patch.object(device, "_waitForPositionAfterMotion"):
            with self.assertLogs("m4.devices.eelt_exapode", level="WARNING") as logs:
                reached = device.setPosition("NAS_A", wait=True)
        self.assertIs(reached, exapode.NasmythPosition.PARK)
        self.assertTrue(any("instead of NAS_A" in m for m in logs.output))


def _frames(device_filter, topic, payload, timestamp=None, seq=1, header=None):
    """KS telemetry frames with a real header (or ``header`` verbatim)."""
    if header is None:
        header = exapode._build_header_frame(
            topic_hash=exapode._TOPIC_HASHES[topic],
            type_hash=exapode._TYPE_HASHES[topic],
            sample_seq=seq,
            timestamp=timestamp,
        )
    return [device_filter, header, payload]


class _ScriptedSub:
    """recv_multipart replacement: each poll (drain until Again) gets one batch."""

    def __init__(self, batches):
        self.batches = [list(b) for b in batches]
        self.current = None

    def __call__(self, flags=0):
        if self.current is None:
            self.current = self.batches.pop(0) if self.batches else []
        if self.current:
            return self.current.pop(0)
        self.current = None
        raise exapode._zmq.Again()


class TestTelemetryFreshness(unittest.TestCase):
    def setUp(self):
        self.clock = _FakeClock()
        patches = [
            patch("m4.devices.eelt_exapode._zmq.Context", unsafe=True),
            patch("m4.devices.eelt_exapode._time.monotonic", side_effect=self.clock.monotonic),
            patch("m4.devices.eelt_exapode._time.sleep", side_effect=self.clock.sleep),
        ]
        mocks = [p.start() for p in patches]
        for p in patches:
            self.addCleanup(p.stop)
        self.context_mock = mocks[0]

    def _make(self, cls, batches=()):
        sub, pub = MagicMock(), MagicMock()
        sub.recv_multipart.side_effect = _ScriptedSub(batches)
        context = MagicMock()
        context.socket.side_effect = [sub, pub]
        self.context_mock.return_value = context
        return cls("192.168.125.132", 56000, 57000), sub

    # ------------------------------------------------------------ header

    def test_decode_header_roundtrip_including_negative_topic_hash(self):
        for topic in ("ks:hp:mirror_pos", "ks:hp:setpoint_dof", "ks:sm:global_health"):
            filt = exapode._build_filter_frame(exapode._TOPIC_HASHES[topic], 17)
            header = _frames(filt, topic, b"", timestamp=1700000000.25, seq=42)[1]
            self.assertEqual(exapode._decode_header(filt, header), (1700000000.25, 42))

    def test_decode_header_rejects_topic_mismatch(self):
        filt = exapode._build_filter_frame(exapode._TOPIC_HASHES["ks:sm:pos"], 17)
        header = _frames(filt, "ks:hp:mirror_pos", b"", timestamp=1.0)[1]
        with self.assertRaises(ValueError):
            exapode._decode_header(filt, header)

    def test_decode_header_tolerates_garbage_and_zero_timestamp(self):
        filt = exapode._build_filter_frame(exapode._TOPIC_HASHES["ks:sm:pos"], 17)
        self.assertEqual(exapode._decode_header(filt, b"h"), (None, None))
        self.assertEqual(exapode._decode_header(filt, b""), (None, None))
        header = _frames(filt, "ks:sm:pos", b"", timestamp=0.0, seq=3)[1]
        self.assertEqual(exapode._decode_header(filt, header), (None, 3))

    def test_mismatched_header_sample_is_rejected(self):
        device, sub = self._make(exapode.NyasmithSwitcher)
        good = _frames(device._sm_pos_filter, "ks:sm:pos", _sm_pos_payload(1, 1, 0, 0, 0), 10.0)
        bad = _frames(
            device._sm_pos_filter, "ks:hp:mirror_pos", _sm_pos_payload(2, 2, 0, 0, 0), 11.0
        )
        sub.recv_multipart.side_effect = _ScriptedSub([[good], [bad]])
        self.assertIs(device.getPosition(), exapode.NasmythPosition.NAS_A)
        self.assertIs(device.getPosition(), exapode.NasmythPosition.NAS_A)

    # --------------------------------------------------------- staleness

    def test_telemetry_info_and_rate_aware_staleness(self):
        device, _ = self._make(exapode.NyasmithSwitcher)
        device._sub.recv_multipart.side_effect = _ScriptedSub([[
            _frames(device._sm_pos_filter, "ks:sm:pos", _sm_pos_payload(1, 1, 0, 0, 0), 500.0, seq=7),
            _frames(device._health_filter, "ks:sm:global_health", _sm_health_payload(0, int(GS.STANDBY)), 500.0),
        ]])
        info = device.getTelemetryInfo()
        self.assertEqual(info["ks:sm:pos"]["timestamp"], 500.0)
        self.assertEqual(info["ks:sm:pos"]["sample_seq"], 7)
        self.assertFalse(info["ks:sm:pos"]["stale"])

        self.clock.now += 5.0  # sm_pos is published every 10 s: not stale yet
        info = device.getTelemetryInfo()
        self.assertFalse(info["ks:sm:pos"]["stale"])
        self.assertTrue(info["ks:sm:global_health"]["stale"])  # 10 Hz topic
        self.assertAlmostEqual(info["ks:sm:pos"]["received_ago"], 5.0)

        self.clock.now += 20.0
        self.assertTrue(device.getTelemetryInfo()["ks:sm:pos"]["stale"])

    def test_never_received_topics_are_stale(self):
        device, _ = self._make(exapode.M4Hexapode)
        info = device.getTelemetryInfo()
        self.assertEqual(set(info), {"ks:hp:mirror_pos", "ks:hp:global_health"})
        self.assertTrue(all(v["stale"] and v["timestamp"] is None for v in info.values()))

    # ------------------------------------------- position after motion

    def _sm_batches(self, device, final_pos_batch_header=None):
        pos = device._sm_pos_filter
        hl = device._health_filter
        H = lambda st, ts: _frames(hl, "ks:sm:global_health", _sm_health_payload(0, int(st)), ts)
        P = lambda nas, ts: _frames(pos, "ks:sm:pos", _sm_pos_payload(nas, 2, 0, 0, 0), ts)
        return [
            [H(GS.STANDBY, 1000.0), P(1, 995.0)],   # before the command
            [H(GS.MOVING, 1001.0)],
            [H(GS.MOVING, 1002.0)],
            [H(GS.STANDBY, 1003.0), P(1, 1002.5)],  # motion ends; sm_pos predates the end
            [],
            [H(GS.STANDBY, 1004.0)],
            [P(2, 1010.0)],                         # first sm_pos after the end
        ]

    def test_sm_set_position_waits_for_sm_pos_published_after_motion(self):
        device, sub = self._make(exapode.NyasmithSwitcher)
        sub.recv_multipart.side_effect = _ScriptedSub(self._sm_batches(device))
        with patch.object(exapode._logger, "warning") as warn:
            reached = device.setPosition("NAS_B", wait=True, timeout=30)
        self.assertIs(reached, exapode.NasmythPosition.NAS_B)
        self.assertFalse(
            any("instead of" in str(c.args[0]) for c in warn.call_args_list)
        )

    def test_wait_for_position_warns_with_only_old_samples(self):
        device, sub = self._make(exapode.NyasmithSwitcher)
        batches = self._sm_batches(device)[:4]  # sm_pos never refreshed after the end
        sub.recv_multipart.side_effect = _ScriptedSub(batches)
        device.waitForMotionEnd(timeout=30)
        t0 = self.clock.now
        with self.assertLogs("m4.devices.eelt_exapode", level="WARNING") as logs:
            self.assertFalse(device._waitForPositionAfterMotion(timeout=3.0))
        self.assertGreaterEqual(self.clock.now - t0, 3.0)
        self.assertTrue(any("ks:sm:pos" in m for m in logs.output))
        self.assertIs(device._position, exapode.NasmythPosition.NAS_A)

    def test_hp_same_poll_position_accepted_by_ks_timestamp(self):
        device, sub = self._make(exapode.M4Hexapode)
        hl, pos = device._health_filter, device._mirror_pos_filter
        H = lambda st, ts: _frames(hl, "ks:hp:global_health", _hp_health_payload([0] * 6, int(st)), ts)
        P = lambda v, ts: _frames(pos, "ks:hp:mirror_pos", exapode._encode_packed_doubles(1, [v] * 6), ts)
        sub.recv_multipart.side_effect = _ScriptedSub([
            [H(GS.MOVING, 10.0), P(0.0005, 10.0)],
            [H(GS.STANDBY, 10.1), P(0.001, 10.1)],  # equal ts, same poll: trusted
        ])
        t0 = self.clock.now
        device.setPosition([0, 0, 1, 0, 0, 0], timeout=10)
        testing.assert_allclose(device._position[:3], [1.0] * 3)
        # only the single poll interval spent while MOVING: no extra waiting
        self.assertAlmostEqual(self.clock.now - t0, 0.1)

    def test_hp_same_poll_older_position_rejected(self):
        device, sub = self._make(exapode.M4Hexapode)
        hl, pos = device._health_filter, device._mirror_pos_filter
        H = lambda st, ts: _frames(hl, "ks:hp:global_health", _hp_health_payload([0] * 6, int(st)), ts)
        P = lambda v, ts: _frames(pos, "ks:hp:mirror_pos", exapode._encode_packed_doubles(1, [v] * 6), ts)
        sub.recv_multipart.side_effect = _ScriptedSub([
            [H(GS.MOVING, 10.0)],
            [H(GS.STANDBY, 10.2), P(0.0005, 10.15)],  # predates the end
            [P(0.001, 10.25)],
        ])
        device.setPosition([0, 0, 1, 0, 0, 0], timeout=10)
        testing.assert_allclose(device._position[:3], [1.0] * 3)

    def test_mixed_timestamp_availability_uses_poll_order(self):
        ref = exapode._Sample(timestamp=None, sample_seq=None, received=0.0, poll=5)
        self.assertFalse(exapode._is_published_after(exapode._Sample(99.0, 1, 0.0, 5), ref))
        self.assertTrue(exapode._is_published_after(exapode._Sample(99.0, 1, 0.0, 6), ref))
        ref = exapode._Sample(timestamp=50.0, sample_seq=1, received=0.0, poll=5)
        self.assertFalse(exapode._is_published_after(exapode._Sample(None, None, 0.0, 5), ref))
        self.assertTrue(exapode._is_published_after(exapode._Sample(None, None, 0.0, 6), ref))
        # both timestamped: KS clock wins over poll order
        self.assertTrue(exapode._is_published_after(exapode._Sample(50.0, 2, 0.0, 5), ref))
        self.assertFalse(exapode._is_published_after(exapode._Sample(49.9, 2, 0.0, 9), ref))

    def test_wait_for_position_fallback_warns_on_timeout(self):
        device, sub = self._make(exapode.M4Hexapode)
        hl, pos = device._health_filter, device._mirror_pos_filter
        sub.recv_multipart.side_effect = _ScriptedSub([
            [[hl, b"h", _hp_health_payload([0] * 6, int(GS.MOVING))]],
            [[hl, b"h", _hp_health_payload([0] * 6, int(GS.STANDBY))],
             [pos, b"h", exapode._encode_packed_doubles(1, [0.001] * 6)]],
        ])
        device.waitForMotionEnd(timeout=10)
        with self.assertLogs("m4.devices.eelt_exapode", level="WARNING"):
            self.assertFalse(device._waitForPositionAfterMotion(timeout=1.0))

    def test_non_finite_header_timestamp_is_ignored(self):
        filt = exapode._build_filter_frame(exapode._TOPIC_HASHES["ks:sm:pos"], 17)
        for bad in (float("inf"), float("nan"), -5.0):
            header = _frames(filt, "ks:sm:pos", b"", timestamp=bad, seq=4)[1]
            self.assertEqual(exapode._decode_header(filt, header), (None, 4))

    def test_wait_for_position_without_header_timestamps_needs_later_poll(self):
        device, sub = self._make(exapode.M4Hexapode)
        hl, pos = device._health_filter, device._mirror_pos_filter
        H = lambda st: [hl, b"h", _hp_health_payload([0] * 6, int(st))]
        P = lambda v: [pos, b"h", exapode._encode_packed_doubles(1, [v] * 6)]
        sub.recv_multipart.side_effect = _ScriptedSub([
            [H(GS.MOVING)],
            [H(GS.STANDBY), P(0.001)],  # same poll as the end: not trusted
            [P(0.002)],
        ])
        device.waitForMotionEnd(timeout=10)
        device._waitForPositionAfterMotion(timeout=5)
        testing.assert_allclose(device._position[:3], [2.0] * 3)
