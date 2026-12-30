"""
Author(s):
----------
- Runa Briguglio - INAF - Osservatorio Astrofisico di Arcetri : written in 2024

Description
-----------
This module provides "user-level" scripts for using the M4 Optical Test Tower (OTT) and its devices, in the frame of the M4 Optical Calibration and Verification.
The scripts consist of high level functions called/initialized with pre-defined parameters and configurations, which are specifically set for that specific, user-level action.
The configurations are defined in a userconfiguration.py file.
Such user-scripts include:
    - Scripts for setting up the OTT for specific actions such as alignment or DM measurement.
    - Scripts for configuration of the OTT interferometer with pre-defined configuration file.
    - Scripts for the calibration and correction of the optical alignment.
    - Scripts for collecting noise and monitoring measurements and to analyze them (TBC)
    - Scripts for commanding at high level the DM for common operations

How to Use it
-------------
Hardware Requirement:
    - The OTT shall be fully functional, including PLC connected, PAR and RefMirr actuators powered up and connected, PAR and RefMirr translation stages homed,...
    - The 4SightFocus Sw shall be up and running on the 4D PC and the shared folders mounted in the calibration workstation
    - The DM is not mandatory, as the scripts may be initialized also with no DM defined,. This configuration allows full control of the OTT and interferometer for alignment and monitoring.

Usage Example
-------------
>>> import m4
>>> ott,_,interf=m4.create_ott()
>>> from m4 import userscripts
>>> ottuser = OTTScripts(ott, interf)
>>> # everything is ready
>>>

"""

import numpy as np
import opticalib
import os
from opticalib.core.config import load as lya
pval = opticalib.core.config._parse_val
#from m4.configuration import userconfig as myconf
## patch to work from MicWs
import getpass
_wsname = getpass.getuser()#_wsname = os.getlogin()
if _wsname == 'optdev':
    import Microgate.utils.setupLog as setupLog
    setupLog.consoleProfile()


# from m4 import main, noise  # main is no longer required for alignment
# from m4 import noise
# from m4 import main  # this is to be removed
# from m4.configuration import update_folder_paths as ufp

# from m4.utils import markers as mrk
# from m4.mini_OTT import measurements
# from m4.analyzers import timehistory as th
# from m4.utils.alignment import Alignment
# from opticalib import alignment
from m4 import alignment
from m4.devices import opt_beam
from m4.configuration import ott_status as ottstat
# temporary modification
'''
from opticalib.dmutils import (
    iff_module as ifm,
    iff_processing as ifp,
    iff_preparation as ifa,
)
'''
from opticalib.dmutils import  iff_processing as ifp, iff_preparation as ifa
from opticalib.procedures import iff as ifa

import configparser as cp
getconfig = cp.ConfigParser()
from opticalib.dmutils.flattening import Flattening
from opticalib import analyzer as imgaz
from opticalib.ground import modal_decomposer as mdl
from m4 import ott_measurements as measurements
from m4.utils import markers as mrk

configfilename = 'userconfiguration.yaml'

# fn = ufp.folders

def saveOTTStatus(basep, tn, theott, save_temperatures = False):
    """
    This function saves the relevant information about the current OTT configuration, in terms of components orientation and relative positioning.
    parameters
    ----------
    basep: string
        the base path where to save the OTT structure
    tn:  string
        the specific tracknum where to save the data
    save_temperatures: bool
        keyword to trigger or not the saving of the temperatures file
    """
    thefold = os.path.join(basep,tn)
    print('Saving the OTT status in: '+ thefold)
    ottstat.save_positions(thefold, theott)
    if save_temperatures == True:
        ottstat.save_temperatures(thefold, theott)


def read_userconfig(masterkey,label="BASE"):
    """
    The function reads the user configuration file and returns the values in the wanted key    
    Parameters
    ----------
    masterkey:  string
        the base key where to extract the value from
    label: string
        a second-level key
    Returns
    z: 
        the wanted configuration value
    ----------

    """
    myconf = lya(os.path.join(opticalib.folders.CONFIGURATION_FOLDER,configfilename))
    theconf = myconf[masterkey]
    z = theconf.get(label)
    if z == None:
        return theconf
    else:
        return z

def userconfig_info():
    """
    The function prints all the keys in the configuration file    
    Parameters
    ----------

    Returns
    ----------

    """

    keys = ['CONFIGURATION4D','OTTMECH','OTTCAL','MEASUREMENT','DM_CONFIG','IFF_PROCESSING']
    val = []
    for i in keys:
        a = read_userconfig(i)
        val.append(a)
        print(' *** ',i)
        k0 = a.keys()
        for t in k0:
            print(t, '  --> ', a.get(t))

def get_4Doffset(tn):
    """
    The function reads the camera settings file in a specific tracknum and returns the camera offset values
    Parameters
    ----------
    tn: string
        the tracknum where to search the camera setting file
    Returns
    ----------
    offs: tuple
        a 2 values tuple with the camera offset
    """

    sett = opticalib.get_camera_settings(tn)
    offs = sett[2:4]
    #camsett =  opticalib.get_file_list(tn,key = 'Setting')
    ##if len(camsett) == 0:
        ##camsett =  opt.get_file_list(tnlist[i],key = '4DSett')
    #getconfig.read(camsett)
    #offx = int(float(getconfig['ACA2440']['OffsetX']))
    #offy = int(float(getconfig['ACA2440']['OffsetY']))
    return offs
            
   
def into_full_frame(img, offs):
    """
    The function inserts a given frame into a standard full frame (2048,2048) based on the offset values
    Parameters
    ----------
    img: masked array
        the image to be full_framed
    offs: tuple
        the offset values
    Returns
    ----------
    fullimg: masked array
        the full_frames image

    """

    off = offs.copy()
    off = np.flip(off)
    nfullpix = np.array([2048, 2048])
    fullimg = np.full(nfullpix, np.nan)  # was   _np.zeros(nfullpix)
    fullmask = np.ones(nfullpix)
    offx = off[0]
    offy = off[1]
    sx = np.shape(img)[0]  # croppar[2]
    sy = np.shape(img)[1]  # croppar[3]
    fullimg[offx : offx + sx, offy : offy + sy] = img.data
    fullmask[offx : offx + sx, offy : offy + sy] = img.mask
    fullimg = np.ma.masked_array(fullimg, fullmask)
    return fullimg

def load_remapped_parabola(partn = None):
    """
    The function loads the fits file containing the map of the Parabolic mirror after geometric remapping based on markers. 
    !!! The result is SURFACE, SINGLE PASS. Multiply by -2 to obtain the current cavity offset.
    Parameters
    ----------
    partn: string
        the tracknum where the image is stored
    Returns
    ----------
    fullimg: masked array
        the remapped parabola

    """
    myconfottcal = read_userconfig('OTTCAL')
    the_partn = myconfottcal['remappedpar_tn'] if partn is None else partn
    parabolamap  = opticalib.load_fits(os.path.join(opticalib.folders.OPT_DATA_ROOT_FOLDER,'ParabolaRemapped',the_partn,'par_remapped.fits'))
    print('Surface map is SFE, single pass')
    print('Calibration and processing Tracknum is: ',the_partn)
    return parabolamap

def register_remapped_parabola(partn = None, footprint=None):
    """
    The function loads the file of the remapped parabola remapped and shift it according to the current footpint.
    The defaults are set to None as the SW will automatically search for the last file in the folder
    Parameters
    ----------

    Returns
    ----------

    """
    '''
    thepar = load_remapped_parabola()
    c0 = mrk.readParCenter()
    thepar = np.shift(thepar,
    '''
    pass

def fit_ott_zernike(img, zlist):
    """
    The function computes the Zernike coefficients on a frame, considering the  Parabola map as the Zernike unitary circle.
    Parameters
    ----------
    img: masked array
        the image where to compute the Zernikes
    zlist: list
        the list of Zernike indexes to be fitted, starting from 1=piston
    Returns
    ----------
    cc: tuple
        the Zernike coefficients
    """
    parmap = load_remapped_parabola()
    zfitg = mdl.ZernikeFitter(parmap)
    cc, _ = zfitg.fit(img, zlist)
    return cc

class OTTScripts:
    """
    xxx

    Methods
    =======
    configureOTT4Alignment
    configureOTTrefMirrorOut
    configureOTT4Segment
    whereisRef
    whereisBeam
    alignM4TT
    alignOTT
    alignComa
    alignFocus
    calibrateOTTAlignment
    calibrateM4Alignment
    config4D4Alignment
    config4D4Markers

    acquireNoise
    acquireTimeAverage
    analyzeTimeAverage
    acquireCurrentFootprint

    """

    def __init__(self, ott=None, interf=None):
        """The Constructor"""
        self._ott    = ott
        self._interf = interf
        self.meas    = measurements.Measurements(self._interf, self._ott)
        self.alignment  = alignment.OttAligner(self._ott, self._interf)
        self.collimator = opt_beam.Parabola(self._ott)
        self.revolver   = opt_beam.AngleRotator(self._ott)
        self.refMirror  = opt_beam.ReferenceMirror(self._ott)
        self.myconf4d     = read_userconfig('CONFIGURATION4D')
        self.myconfott    = read_userconfig('OTTMECH')
        self.myconfottcal = read_userconfig('OTTCAL')
        print('Tell me, Master')

    def deployReferenceMirror(self):
        """
        This function moves the Reference Mirror to the defined position in the OTT to allow the optical alignment.
        Parameters
        ----------

        Returns
        -------
        """
        print("Moving Reference Mirror to " + str(self.myconfott['rmslider4alignment']))
        self.refMirror.moveRmsTo(self.myconfott['rmslider4alignment'])

    def retractReferenceMirror(self):
        """
        This function moves the Reference Mirror to the defined position outside the PAR footprint when measuring M4

        Parameters
        ----------

        Returns
        -------
        """
        conf = self.myconfott['rmsliderout']
        print("Moving Reference Mirror outside the beam to" + str(conf))
        self.refMirror.moveRmsTo(conf)

    def deployBeam4Center(self):
        """
        This function moves the Parabolic Mirror to the defined position in the OTT to view the M4 segment.
        Parameters
        ----------

        Returns
        -------
        """
        #conf = self.myconfott['parslider4center']
        conf = 0
        print("Moving Truss to " + str(conf))
        self.collimator.moveTrussTo(conf)


    def deployBeam4Segment(self):
        """
        This function moves the Parabolic Mirror to the defined position in the OTT to view the M4 segment.
        Parameters
        ----------

        Returns
        -------
        """
        conf = self.myconfott['parslider4segment']
        print("Moving Truss to " + str(conf))
        self.collimator.moveTrussTo(conf)
        
    def rotateOTT4Segment(self, segment):
        """
        This function moves the Rotator Parabolic Mirror to a defined position in the OTT to view a specific M4 segment.
        Parameters
        ----------

        Returns
        -------
        """
        #conf = self.myconfott['parslider4segment']
        #print("Moving Truss to " + str(conf))
        #self.revolver.set_position(60*segment)


    def whereisRef(self):
        """
        This function returns the position of the Ref Mirror in the OTT in M4-centered coordinates.
        Parameters
        ----------

        Returns
        -------
        pp    :  float
            RefMirror position
        """
        pp = self.refMirror.rmsGetPosition()
        print(str(pp))
        return pp

    def whereisBeam(self):
        """
        This function returns the position of the Parabolic mirror mount (Truss) in the OTT in M4-centered coordinates.

        Parameters
        ----------

        Returns
        pp    : float
            PAR mirror position
        -------
        """
        pp = self.collimator.trussGetPosition()
        print(str(pp))
        return pp

    def generalAlignment(self, zz, dof, nframes=4, move=0, removePar=True):
        """
        This function is a general script for managing the alignment, to be used in different configurations to align different items and different Zernikes in the OTT
        Parameters
        ----------
        zz   :  list
            List of Zernike indexes to be corrected. Zernike modes are organized in this scope with the following indexing:
            0 - Tip
            1 - Tilt
            2 - Focus
            3 - ComaX
            4 - ComaY
        dof  : list
            List of indexes of the Degrees of Freedom to be corrected. DoF are organized according with the following convention, which in turn is that adopted in the alignment configuration file:
            0 - PAR dZ == PAR Piston
            1 - PAR rX == PAR Tip
            2 - PAR rY == PAR Tilt
            3 - RM  rX == RefMirr Tip
            4 - RM  rY == RefMirr Tilt
            5 - M4  rX == M4 Tip
            6 - M4  rY == M4 Tip
        nframes   :  int
            Number of frames to be averaged to acquire the image for computing the Zernike to be corrected
        move      :  int
           Flag to indicate whether to apply the correction movement (1) or not (0)
        removePar :  bool
            Flag to indicate whether the PAR figure shall be removed or not.
        Returns
        -------
        """
        conf = self.myconfottcal['alignmentCalibration_tn']
        cavity_or_dm = 'cavity'
        if dof is [5,6]:
            cavity_or_dm = 'dm'
        self.config4D4Alignment(cavity_or_dm)
        self.alignment.load_calibration(conf)
        doit, tnPar = self._checkAlignmInfo(move, removePar)
        if removePar == True:  # qui bisogna aggiungere il Tn dell'allineamento!!
            print("Reload fitting_surface, ToBeChecked!")
        self.alignment.correct_alignment(dof, zz, move, nframes)
        print('Check the results in:', opticalib.folders.BASE_DATA_PATH+opticalib.folders.ALIGNMENT_ROOT_FOLDER+'AlignmentLog.txt')


    def alignM4TT(self, nframes, move=0, removePar=True):
        """
        This function moves the M4 Hexapod to correct the TipTilt on the M4 visible segment. TBD!! This part shall be expanded to manage the different rotation angles in the OTT,and also the CenterView.
        Parameters
        ----------
        nframes   :  int
            Number of frames to be averaged to acquire the image for computing the Zernike to be corrected
        move      :  int
           Flag to indicate whether to apply the correction movement (1) or not (0)
        removePar :  bool
            Flag to indicate whether the PAR figure shall be removed or not.
        Returns
        -------
        """
        zz = np.array([0, 1])
        dd = np.array([5, 6])
        self.generalAlignment(zz, dd, nframes, move, removePar)

    def alignOTT(self, nframes, move=0, removePar=True):
        """
        This function correct the RefMirror orientation to minimioze the tilt as seen on the RefMirror footprint.
        Parameters
        ----------
        nframes   :  int
            Number of frames to be averaged to acquire the image for computing the Zernike to be corrected
            move      :  int
               Flag to indicate whether to apply the correction movement (1) or not (0)
            removePar :  bool
                Flag to indicate whether the PAR figure shall be removed or not.
        Returns
        -------
        """
        zz = np.array([0, 1])
        dd = np.array([3, 4])
        self.generalAlignment(zz, dd, nframes, move, removePar)

    def alignComa(self, nframes, move=0, removePar=True):
        """
                This function corrects the Parabola and Ref Mirror orientations to minimize Tilt and Coma, as measured over the RefMirror footprint.
                Parameters
                ----------
                nframes   :  int
                    Number of frames to be averaged to acquire the image for computing the Zernik
        e to be corrected
                move      :  int
                   Flag to indicate whether to apply the correction movement (1) or not (0)
                removePar :  bool
                    Flag to indicate whether the PAR figure shall be removed or not.
                Returns
                -------
        """
        zz = np.array([0, 1, 3, 4])
        dd = np.array([1, 2, 3, 4])
        self.generalAlignment(zz, dd, nframes, move, removePar)

    def alignFocus(self, nframes, move=0, removePar=True):
        """
                This function corrects the vertical (piston) position of the Parabola to minimize the focus as measured over the Ref Mirror footprint.

                Parameters
                ----------
                nframes   :  int
                    Number of frames to be averaged to acquire the image for computing the Zernik
        e to be corrected
                move      :  int
                   Flag to indicate whether to apply the correction movement (1) or not (0)
                removePar :  bool
                    Flag to indicate whether the PAR figure shall be removed or not.
                Returns
                -------
        """
        zz = np.array([2])
        dd = np.array([0])
        self.generalAlignment(zz, dd, nframes, move, removePar)

    def calibrateOTTAlignment(self,  n_frames= 25, save=True):
        """
                This function measures the alignment calibration for the OTT, as the Zernike amplitude (fotted over the RefMirror area and with the PAR as pupil, corresponding to the displacement of each relevant DoF in the OTT. In particular, the PAR dZ, rX and rY and RefMirr rX and rY are moved, while measuring tip, tilt, focus and both comaX and comaY.
                Parameters
                ----------
                cmdAmp     :   list
                    Amplitude, in natural dimensions for the PLC [mm and arcsec], for each DoF. M4 tip tilt are zeroed to skip the execution of M4 hexapod commands.
                n_frames   :   int
                    Number of frames to be averaged to acquire the image for computing the Zernik
        e to be corrected
                save      :  bool
                    Flag to indicate whether to save or not the data


                Returns
                -------
        """
        
        self.config4D4Alignment(cavity_or_dm = 'cavity')
        doit, tnPar = self._checkAlignmInfo(1, removePar)
        par_pist = self.myconfott['alignCal_parPist']
        par_tip, par_tilt = self.myconfott['alignCal_parTip'], self.myconfott['alignCal_parTilt']
        rm_tip, rm_tilt = self.myconfott['alignCal_rmTip'], self.myconfott['alignCal_rmTilt']
        m4_tip, m4_tilt = self.myconfott['alignCal_m4Tip'] * 0, self.myconfott['alignCal_m4Tilt'] * 0

        command_amp_vector = np.array(
            [par_pist, par_tip, par_tilt, rm_tip, rm_tilt, m4_tip, m4_tilt]
        )
        print(
            "Calibrating the OTT alignment, with the following command amplitudes and Parabola removal option:"
        )
        print(command_amp_vector)
        print(tnPar)
        tncal = al.calibrate_alignment(command_amp_vector, n_frames,save=True)
        return tncal

    def calibrateM4Alignment(self, n_frames, save=True):
        """
                This function measures the alignment calibration for the OTT, as the Zernike amplitude (fotted over the RefMirror area and with the PAR as pupil, corresponding to the displacement of each relevant DoF in the OTT. In particular, the PAR dZ, rX and rY and RefMirr rX and rY are moved, while measuring tip, tilt, focus and both comaX and comaY.
                Parameters
                ----------
                cmdAmp     :   list
                    Amplitude, in natural dimensions for the PLC [mm and arcsec], for each DoF. PAR and RefMirr Dof are zeroed to skip the execution of the associated commands.
                n_frames   :   int
                    Number of frames to be averaged to acquire the image for computing the Zernik
        e to be corrected
                save      : bool
                    Flag to indicate whether to save or not the data

                Returns
                -------
        """
        self.config4D4Alignment(cavity_or_dm = 'dm')
        doit, tnPar = self._checkAlignmInfo(1, removePar)

        par_pist = self.myconfott['alignCal_parPist']*0
        par_tip, par_tilt = self.myconfott['alignCal_parTip']*0, self.myconfott['alignCal_parTilt']*0
        rm_tip, rm_tilt = self.myconfott['alignCal_rmTip']*0, self.myconfott['alignCal_rmTilt']*0
        m4_tip, m4_tilt = self.myconfott['alignCal_m4Tip'] , self.myconfott['alignCal_m4Tilt'] 

        command_amp_vector = np.array(
            [par_pist, par_tip, par_tilt, rm_tip, rm_tilt, m4_tip, m4_tilt]
        )
        print(
            "Calibrating the OTT alignment, with the following command amplitudes and Parabola removal option:"
        )
        print(command_amp_vector)
        print(tnPar)
        tncal = al.calibrate_alignment(cmdAmp, n_frames,save=True)
        return tncal

    def currentMisalignment(self, cavity_or_dm = 'cavity', nframes = 16, removePar = True):
        """
        The function collects n interferometer frames and computes the alignment Zernikesover the Parabola map
        Parameters
        ----------
        cavity_or_dm: string
            a string to select the 4D configuration file to be loaded, either the one for the M4 segment or the RB
        nframes: int
            the number of frames to average together
        removePar: bool
            to flat if the PAR map shall be removed from the computation or not
        Returns
        ----------
        zernm: array
            the Zernike coefficients (averaged over the n frames)
        zernerr: array
            the StD, per Zernike, computed over the nframes as an indication of the measurement error, or measurement repeatability 
        """

        self.config4D4Alignment(cavity_or_dm)
        doit, tnPar = self._checkAlignmInfo(0, removePar)
        zernres = []
        for i in range(nframes):
            fullimg = self._interf.acquire_full_frame()
            zernres.append(self.alignment._zern_routine(fullimg))
        zernres = np.array(zernres)
        zernm   = np.mean(zernres,0)
        zernerr = np.std(zernres,0)
        print('Residual alignment (Tip, Tilt, Focus, ComaX, ComaY) & Measurement error:')
        print(zernm)
        print(zernerr)
        return zernm, zernerr


    def config4D4Alignment(self, cavity_or_dm = 'cavity'):
        """
        The function communicates with the 4D Focus SW to load the interferometer configuration file to enable the optical alignment.
        Parameters
        ----------
        cavity_or_dm: string
            a string to select the 4D configuration file to be loaded, either the one for the M4 segment or the RB
        Returns
        -------
        """
        
        if cavity_or_dm == 'cavity':
            cfile = self.myconf4d['OTTalignmentconfig']
        if cavity_or_dm == 'dm':
            cfile = self.myconf4d['M4alignmentconfig']
        print("Applying 4D configuration file: " + cfile)
        self._interf.load_configuration(cfile)


    def config4D4Segment(self, segment = None):
        """
        The function communicates with the 4D Focus SW to load the interferometer configuration file to enable the optical alignment.
        Parameters
        ----------
        segment: int
            the int indicating the segment ID to properly assemble the 4D configuration file
        Returns
        -------
        """
        if segment is None:
            cfile = self.myconf4d['segmentconfig']
        print("Applying 4D configuration file: " + cfile)
        self._interf.load_configuration(cfile)

    def config4D4Markers(self):
        """
        The function communicates with the 4D Focus SW to load the interferometer configuration file to enable the acquisition of the markers.

        Parameters
        ----------

        Returns
        -------
        """
        conf = self.myconf4d['markerconfig']
        print("Applying 4D configuration file: " + conf)
        self._interf.load_configuration(conf)


    def _checkAlignmInfo(self, move, removePar):
        """
        The function packs conveniently some general information for the alignment procedures to allow the standardization of the call
        Parameters
        ----------
        move: int
            flag to select to move or not the actuator
        removePar: bool
            a flag to select if the PAR shall be removed or not
        Returns
        ----------
        doit: bool
            indicator to select if the movement shall be applied
        tnPar: string
            the tracknum with the remapped parabola
        """

        if move == 0:
            print("Running in test mode, specify move=1 to actually align the OTT")
            doit = False
        else:
            doit = True
        if removePar == True:
            tnPar = self.myconfottcal['remappedpar_tn']
        else:
            tnPar = None
        return doit, tnPar

    def shiftAndTrackFlat(self):
        """
        moves the RM and adjusts the alignment at each steps
        """
        pass

    def shiftAndTrackTruss(self):
        pass



class MeasurementScripts:
    """
    xxx

    Methods
    =======
    acquireNoise
    acquireTimeAverage
    analyzeTimeAverage
    acquireCurrentFootprint

    """

    def __init__(self, ott=None, interf=None, dm=None):
        """The Constructor"""
        print('Tell me, Master')
        self._ott    = ott
        self._interf = interf
        self._dm     = dm
        self.meas    = measurements.Measurements(interf, ott)
        #self.alignment  = alignment.OttAligner(ott, interf) is it requested?
        #self.collimator = opt_beam.Parabola(ott)
        #self.refMirror  = opt_beam.ReferenceMirror(ott)
        self.myconf4d = read_userconfig('CONFIGURATION4D')
        self.myconfott= read_userconfig('OTTMECH')
        self.myconfottcal = read_userconfig('OTTCAL')
        self.myconfmeas   = read_userconfig('MEASUREMENT')

    def acquireNoise(self,process = False):
        """
        This function collect a large number of 4D frames to estimate the current measurement noise.
        Parameters
        ----------
        process: bool
            a flag to select if the raw frames shall be converted into phasemaps or not. Since processing is very time consuming, the default is False. Frames can be processed at a later time

        Returns
        ----------
        tn: string
            the tracknum where the frames are saved
        """

        '''
        '''
        self._interf.load_configuration(self.myconf4d['noiseconfig'])
        tn = self._interf.capture(self.myconfmeas['noise_nframes'])
        thefold = os.path.join(opticalib.folders.OPD_IMAGES_ROOT_FOLDER,tn)
        #saveOTTStatus(opticalib.folders.OPD_IMAGES_ROOT_FOLDER,tn, self._ott, save_temperatures=True)

        if process == True:
            self._interf.produce(tn)
            self._interf.load_configuration(self.myconf4d['baseconfig'])
            analyzeNoise(tn)
            #dfpath = fn.OPD_IMAGES_ROOT_FOLDER + "/" + tn + "/"
            #noise.convection_noise(dfpath, myconf.noise_tau_vector)
            #noise.noise_vibrations(dfpath, myconf.noise.difftemplate)
        return tn

    def analyzeNoise(tn):
        """
        The function evaluates the measurement noise from a burst of samples; the noise for absolute measurement is estimated by computing the temporal strucure function of the time series; the noise for differential samplings is evaluated by running the push-pull algorithm and plotting the residual WF RMS for a given template of n frames
        Parameters
        ----------
        tn : string
            the tracknum

        Returns
        ----------

        """

        dfpath = fn.OPD_IMAGES_ROOT_FOLDER + "/" + tn + "/"
        noise.convection_noise(dfpath, self.myconf.noise_tau_vector)
        noise.noise_vibrations(dfpath, self.myconf.noise.difftemplate)


    def acquireTimeSeries(self, nframes, delay=2):
        """
        The function collects a series of frame at a constant (slow) rate
    
        Parameters
        ----------
        nframes: int
            the number of frames to be collected
        delay: float
            the time delay [s] between two frames: please note that the acquisition time is not considered here and it can be as long as 2, 3 s including processing and saving time. This means that delay=0 corresponds to 2, 3 s actual delay

        Returns
        ----------
        tn: string
            the tracknum where frames are saved
        """
        tn = self.meas.opticalMonitoring(nframes, delay)
        saveOTTStatus(opticalib.folders.OPD_SERIES_ROOT_FOLDER,tn, self._ott)
        return tn

    def analyzeTimeSeries(self, tn, zern2remove=[1, 2, 3],fitmode = 'global'):
        """
        The function computes the average of all the frames in a folder and returns the image after removing the alignment (or any) Zernikes 
        Parameters
        ----------
        tn: string
            the tracknum to be analyzed
        zern2remove: list
            the indexes (piston=1) of the Zernike modes to be removed
        fitmode: string
            the method to compute Zernike modes. default is "global" and actually no different method is implemented. 

        Returns
        ----------
        img: masked array
            the resulting frame
        """

        img = imgaz.average_frames(tn)
        zernfit = mdl.ZernikeFitter(img)
        img = zernfit.remove_zernike(img,zern2remove,fitmode)
        return img

    def acquire_ott_cavity(self, segment_or_center_view='segment'):
        '''
        to be verified!!

        This function loads the PAR image calibrated with the CGH and remaps it according the current marker position, acquired on the flight
        '''
        if segment_or_center_view == 'center':
            regconf = 'Center_view'
        if segment_or_center_view == 'segment':
            regconf = 'Segment_view'
        
        #to be decided:
        #acquire marker
        #run parabola_remap_lib.register_par(regconf)
        pass

    def acquireCurrentFootprint(self, get_center=True):
        """
        The function acquires the dataset to identify the markers in the current OTT configuration.
        Parameters
        ----------
        get_center: bool
            a flag to indicate the 4D configuration file to be loaded: with True a configuration file is loaded for masking only the markers on a circle; with False a configuration file is loaded with all the markers masks

        Returns
        ----------
        tn: string
            the tracknum with the data

        """
        if get_center is True:
            markconf = self.myconf4d['circlemarkerconfig']
        if get_center is False:
            markconf = self.myconf4d['markerconfig']
        #the marker config can be created considering all the markers, e.g. in center view for the first time and reading the detector. at 
        tn = mrk.acquireMarkersData(self._interf,threshold=0.6,markersconfig=markconf)
        return tn

    def findParabolaCenter(self,tn, threshold=[0.3,1.4], save = False):
        """
        The function estimates the center of a circular arrangement of markers to find the PAR center.  The function loads a detector image and find the markers location based on a detection threshold. The function is supposed to be iterative untile all the markers are found, and the command SAVE shall be run at last iteration
        Parameters
        ----------
        th: string
            the tracknum to be analyzed
        threshold: tuple
            a 2 elements tuple indicating the fraction (min and max) of expected markers area to identify the markers.
        save: bool
            a flag to indicate wheter to save data or not
        Returns
        ----------

        """
        c0 = mrk.getMarkerPosition(tn, threshold=threshold, center = True, save=save)
        return c0

    def findParabolaMarkers(self, tn, threshold=threshold):
        """
        This function returns the position of markers from a maesurement
        Parameters
        ----------
        tn: string
            the tracknum with data
        threshold: tuple
            a 2 elements tuple indicating the fraction (min and max) of expected markers area to identify the markers.
        Returns
        ----------
        pos: array
                the position of markers in the full frame    

        """
        pos = mrk.getMarkerPosition(tn, threshold=threshold, center = False, save=False)
        return pos

class M4Scripts:
    """
    xxx

    Methods
    =======
    initReconstructor
    loadFlatCommand
    relax
    opticalFlat
    acquireModalIFF
    

    """

    def __init__(self, ott, dm=None, interf=None):
        """The Constructor"""
        #       print('Tell me, Master')

        self.interf = interf
        self.dm = dm
        self.ott = ott
        #temporary modifications
        '''
        self.ifa = opticalib.dmutils.iff_module
        self.ifp = opticalib.dmutils.iff_processing
        from opticalib.dmutils.iff_acquisition_preparation import IFFCapturePreparation as ifa
        #self.ifc = self.ifa.IFFCapturePreparation(dm)
        '''
        self.flattening = None
        myconf4d = read_userconfig('CONFIGURATION4D')
        myconfott= read_userconfig('OTTMECH')
        myconfottcal = read_userconfig('OTTCAL')
        myconfmeas   = read_userconfig('MEASUREMENT')
        self.myconfdmconf   = read_userconfig('DM_CONFIG')
        self.myconfdmmeas   = read_userconfig('DM_MEAS')
        self.myconfiffproc  = read_userconfig('IFF_PROCESSING')
        self._fitting_mask = None



    def initReconstructor(tn):
        """
        Function to load and initialize a reconstructor data structure 
        Parameters
        ----------
        tn: string
            the data tracknum

        Returns
        ----------
        """

        self.flattening = opticalib.dmutils.flattening.Flattening(tn)


    def readBrickTemperature(self, filepath = None):
        """
        A function to read the brick temepratures from the DM electronics and save it    
        Parameters
        ----------
        filepath: string
            the full path to save data

        Returns
        ----------
        tt: array
            the array of temperatures

        """
        tt = []
        for idx, subSys in enumerate(self.dm._aoClient.aoSystem.aoSubSystem):
            tmp = subSys.getStatus()
            print('Sys%d' % idx)
            for nodeIdx, st in enumerate(tmp):
                #print('%2d'% nodeIdx, tmp[nodeIdx].pic.pbData.proc.finTemp)
                tt.append(tmp[nodeIdx].pic.pbData.proc.finTemp)
        tt = np.array(tt)
        if filepath is not None:
            opticalib.save_fits(os.path.join(filepath,'brickTemperatures.fits'),tt)
        return tt

    def loadFlatCommand(self,flattn=None, incremental=10):
        """
        The function loads the actuator positions corresponding to a save flattening vector and applies the command to the DM after checking the bias vectors.
        Parameters
        ----------
        tn     :   str
            the Tracking number where the data are saved. If not passed (None), the default flat (tn saved in userconfig) will be applied

        Returns
        -------
        """
        if flattn is None:
            flattn = self.myconfdmconf['dm_defaultFlatCmd']
        flatfold = opticalib.folders.FLAT_ROOT_FOLDER
        flatfile = os.path.join(flatfold, flattn, 'flatCommand.fits')
        fcmd = opticalib.load_fits(flatfile)
        self.dm.set_shape(fcmd, incremental=incremental)
    
    def relax(self):
        """
        The function is a shortcut for restoring the initial bias command on the DM    
        Parameters
        ----------

        Returns
        ----------

        """

        self.dm.set_shape(-self.dm._last_cmd, differential = True, incremental = 10)
    
    def opticalFlat(self,nmodes, segmentId=[0,1], tn=None, modes2discard=2,nframes=4):
        """
    
        Parameters
        ----------

        Returns
        ----------

        """

        print('Temporary implementation for DP: nmodes are flattened on both shells')
        if tn is None:
            tn = self.myconfdmconf['dm_defaultIFF']
        #if segmentId == [0,1]:
        mid = np.stack((np.arange(nmodes),np.arange(111,111+nmodes)),axis=0).flatten()
        f = opticalib.dmutils.flattening.Flattening(tn)
        tnres = f.apply_flat_command(self.dm, self.interf, mid,modes2discard,nframes=nframes,incremental=10)
        tt = self.readBrickTemperature(os.path.join(opticalib.folders.FLAT_ROOT_FOLDER,tnres))
        saveOTTStatus(opticalib.folders.FLAT_ROOT_FOLDER, tnres, self.ott, save_temperatures = True)
        

    def acquireModalIFF(self, modes, segment, npushpull, n_repetitions=1,amp = None, shuffle = False, view = True):
        """
        The function is a shortcut, with all relevant parameters set, to collect mirror modes influence functions.
        Parameters
        ----------
        modes: list
            the list of mode indexes to be samples
        segment: int
            the id (first = 0) of the segment to be measured
        npushpull: int
            the number of frames in the differential=push-pull algorithm. npushpull=3 --> the measurement template is [+1,-1,+1]
        nrepetitions: int
            the number of push-pull cycles to be repeated, sequentially
        amp: array
            the modal amplitude for the measurement. in the default case None, the amplitude vector contained in a tracknum (in the userconfiguration file) is used
        shuffle: bool
            A flag to indicate if the modes arrangement in the sequence shall be scambled.
        view: bool
            if True, the interferometer is not activated and the measurement is simulated, while the modes are actually applied on the DM. useful for checking the fringes density.

        Returns
        ----------
        tn: string
            the data tracknum
        """

        modalbase = 'mirror'
        theinterf = self.interf if view == False else None
        ampvec = opticalib.load_fits(os.path.join(opticalib.folders.IFFUNCTIONS_ROOT_FOLDER,self.myconfdmmeas['iff_modal_ampTN'],'ampVector.fits')) if (amp is None) else amp
        tn = self.generalIffAcquisition(modes, amp, modalbase,npushpull,shuffle, n_repetitions,segment)
        print(tn)
        return tn

    def acquireZonalIFF(self, modes, segment, npushpull, n_repetitions=1,amp = None, shuffle = False, view = True):
        """
        The function is a shortcut, with all relevant parameters set, to collect single actuators influence functions.
    
        Parameters
        ----------
        modes: list
            the list of actuator indexes to be sampled
        segment: int
            the id (first = 0) of the segment to be measured
        npushpull: int
            the number of frames in the differential=push-pull algorithm. npushpull=3 --> the measurement template is [+1,-1,+1]
        nrepetitions: int
            the number of push-pull cycles to be repeated, sequentially
        amp: array
            the modal amplitude for the measurement. in the default case None, the amplitude vector contained in a tracknum (in the userconfiguration file) is used
        shuffle: bool
            A flag to indicate if the modes arrangement in the sequence shall be scambled.
        view: bool
            if True, the interferometer is not activated and the measurement is simulated, while the modes are actually applied on the DM. useful for checking the fringes density.


        Returns
        ----------
        tn: string
            the tracknum with the data

        """

        modalbase = 'zonal'
        theinterf = self.interf if view == False else None
        ampconf = pval(self.myconfdmmeas['iff_zonal_amp'])
        if type(ampconf) == str:
            ampvec = opticalib.load_fits(os.path.join(opticalib.folders.IFFUNCTIONS_ROOT_FOLDER,self.myconfdmmeas['iff_zonal_amp'],'ampVector.fits'))
        tn = self.generalIffAcquisition(modes, amp, modalbase,npushpull,shuffle, n_repetitions,segment)
        print(tn)
        return tn

    def iffProcess(tn):
        """
        A shortcut for simple processing of IFF data
        Parameters
        ----------
        tn: string
            the tracknum with the data
        Returns
        ----------
        """

        self.ifp.process(tn, save = True, rebin=myconfiffproc["rebinfactor"])

    def iffSingleSegmentProcess(self, tnlist, remove_mean = True, remove_median = False):
        """
    
        Parameters
        ----------

        Returns
        ----------

        """

        self.ifp.process(tnlist, save = True, rebin=myconfiffproc["rebinfactor"])
        tnout = []
        for i in tnlist:
            tnout.append(self.ifp.cubeRoiProcessing(i, activeRoiId = myconfiffproc["segmentRoiID"],fitting_mask = self._fitting_mask, tt_detrend=True, mean_subtraction=remove_mean, roinull=True, median_subtraction = remove_median))
        tnres = self.ifp.stack_cubes(tnout) if len(tnout) > 1 else tnout
        return tnres

    def iffAllSegmentProcess():
        pass

    def generalIffAcquisition(self, modes, amp, modalbase,npushpull, shuffle,n_repetitions, segment = None, interferometer = None):
        """
    
        Parameters
        ----------

        Returns
        ----------

        """
        
       # ampvec = opticalib.load_fits(os.path.join(opticalib.folders.IFFUNCTIONS_ROOT_FOLDER,myconfdmmeas['iff_modal_ampTN'],'ampVector.fits'))
        template = np.ones(npushpull)
        template[1::2]=-1
        if segment is None:
            mlist = modes
        else:
            if hasattr(modes,"__len__"):
                mlist = modes+self.dm.nActsPerSegment*segment
            else:
                mlist = np.arange(modes)+self.dm.nActsPerSegment*segment

        #self.ifa._updateModalBase(modalbase)
        print(mlist)
        print('Interf 2 use:')
        print(interferometer)
        nmodes = len(mlist)
        if type(amp) == float:
            print('Amplitude provided as a single value, reforming for alla modes')
            amp = np.zeros(nmodes)+amp
        tn = opticalib.dmutils.iff_module.iff_data_acquisition(self.dm, interferometer,mlist, amp, template, modalbase, shuffle, n_repetitions)
        return tn
       
    def fitZernCommand(tn, nmodes, tid, roiid=None,n2discard = 2):
        """
    
        Parameters
        ----------

        Returns
        ----------

        """

    #print(tn)
        f = self.initReconstructor(tn)
        #f = Flattening(tn)
        m = f._getMasterMask()
        ss = m.shape
        img = np.zeros(ss)
        mm1 = np.ones(ss)
        mm1[m == False] = 0
        img = np.ma.masked_array(img,mm1)
        zfit = md.ZernikeFitter(img)
        roiimg = roi.roi_generator(img)
        cc, zmat=zfit.fit(img,[1,2,3])
        img.data[img.mask == 0] = zmat[tid,:]
        img.data[roiimg[roiid] == 1] = 0
        img1 = img.copy()
        img1 = np.ma.masked_array(img.data, roiimg[roiid])
        if tid != 0:
            print('Requested mode is not Piston, removing the mean and normalizing to 1 std')
            img1 = img1 - np.ma.mean(img1)
            img1 = img1/img1.std()
        print('Mean, StD')
        print(np.mean(img1));    print(img1.std())
        img.data[roiimg[roiid] == 0] = img1.data[roiimg[roiid] == 0]
        img.data[roiimg[roiid] == 1] = 0
        f.loadImage2Shape(img)
        f.computeRecMat(n2discard)  #nmodes 2 remove
        fcmd = f.computeFlatCmd(nmodes)
        return fcmd



class RequirementScripts:
    """
    xxx

    Methods
    =======
    sampleSlope
    sampleHF
    sampleCurvature
    
    """

    def __init__(self):
        """The Constructor"""
        from m4.analyzers import requirement_analyzer as raz
        self.pixscaleott = 0.00076  # mm/pix in full res 4D
        self.hf_samplerad = 0.015  # mm
        self.rebinfactor = 4
        

    def sampleSlope(self,tn, rebfact = None):
        """
        This function computes the surface slope of a frame against the slope error specification. The average of a time series measurements is computed and the slope is evaluated as the difference between the frame and its rolled one (shifted 1pix in both X and Y), normalized with the pixelscale. The result is rebinned to get rid of the pixel-by-pixel scatter
        Parameters
        ----------
        tn     :   str
            the Tracking number where the data are saved.

        Returns
        -------
        val    : float
            The std of the surface slope error (in arcsec)
        """
        if rebfact is None:
            rebfact = self.rebinfactor
        img = opticalib.analyzer.average_frames(tn)
        dimg = img - _np.roll(img,(1,1),axis=(0,1))
        dimg = az.mode_rebinner(dimg,rebfact)
        dimg = dimg/ (pixscaleott*rebfact) * 206265 #conversion surf --> slope --> arcsec
        return dimg

    def sampleHF(self,image, step = 400):
        """
        This function samples a given frame according to the specification for the HF error and returns the 95-th percentile of the sample. The input frame is obtained after calibrating a M4-segment realization with the local OTT calibration
        Parameters
        ----------
        image     :   array
            the calibrated frame (surface error)

        Returns
        -------
        val    : float
            The 95-th percentile of the WF sample
        """
        #req, list_ima, result_vect =  raz.patches_analysis(image, hf_samplerad, 1/pixscaleott, step=step, n_patches=None)
        image = image.copy()*2
        print('Data converted to WF (2x)')
        _, _, resvect =  raz.patches_analysis(image, hf_samplerad, 1/pixscaleott, step=step, n_patches=None)
        return resvect

    def sampleCurf(self, img):
        """
        This function samples a given frame according to the specification for the curvature error and returns the curvature values of the image. The input frame is obtained after calibrating a M4-segment realization with the local OTT calibration
        Parameters
        ----------
        image     :   array
            the calibrated frame (surface error)

        Returns
        -------
        cval    : array
            The curvature values computed over the frame
        """

        cval = raz.patches_analysis_map(img, 0.04, 1/px_ott, cpatch = 60)
        return cval

