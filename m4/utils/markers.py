import numpy as np
import os
import opticalib as opt
#from m4.ground import read_data
from opticalib.ground.osutils import newtn
from m4.configuration import folders as foldname
import configparser
from matplotlib.pyplot import *
config = configparser.ConfigParser()
from m4.utils import image_registration_lib as imgreg
from m4.utils.parabola_identification import ParabolaActivities

pa = ParabolaActivities()

phasemapname = "surfMap.fits"
fringesname = "fringesImage.fits"
markcentername = "markerCenter.ini"
markerfolder = 'Markers'
markersPath = os.path.join(opt.folders.OPT_DATA_ROOT_FOLDER,markerfolder)  # folder where markers data are saved
# modificare interferometer per aggiungere loadConfiguration
#markersConfig = "D:/config/20240608_negativeMarkersMask50mm.ini"  # negative mask (pass inside marker area)
markersDiam = 7
mlist0 = [2, 3, 4]
mlist1 = [0, 1,5, 6, 8]  # removed the act out of symmetry, or the fitEllipse will find an ellipse. these are markers on a circle to identify the center
## ++++ this list shall be removed. Use instead two different 4D configuration files

def getMarkerPosition(tn, threshold=[0.3,1.4], center = False, save=False):
    """
    The function processes a folder to extract the marker positions
    Parameters
    ----------
    tn     :   str
        the Tracking number where the data are saved.
    threshold: tuple
        a 2 elements tuple indicating the fraction (min and max) of expected markers area to identify the markers.
    center : bool
        a flag to indicate to extract the center or return the coordinates
    save: bool
        a flag to indicate wheter to save the results or not.
    Returns
    -------
    c0    : array
        the center of the marker locations
    """
    #if tn is None:
        #tn = acquireMarkersData(interf)
    print(tn)
    img = loadMarkersData(tn)
    pos = findMarkers(img, surfthresh=threshold)
    imshow(img)
    plot(pos[0,:], pos[1,:],'+')
    if center is False:
        return pos
    else:
        c0 = findMarkersOrigin(pos)
        plot(c0[0],c0[1],'+')
        if save is True:
            fname = os.path.join(markersPath, tn, markcentername)
            fl = open(fname, "w")
            fl.write("[PARABOLA]" + "\n")
            data = "center  = [{:.2f},{:.2f}]".format(c0[0], c0[1])
            print(data)
            fl.write(data)
            fl.close()
        return c0


def acquireMarkersData(interf, threshold=0.6, markersconfig = None):
    """
    The function collects the data necessary to find he marker spots in the OTT.
    Parameters
    ----------
    interf: interferometer object
        the interferometer to be used
    threshold: float
        the intensity threshold for masking the interferometer detector frame and identify the marker spots
    markersconfig:  string(path)
        the 4D configuration file to be loaded

    Returns
    ----------
    tn: string
        tracking number where data are saved
    """
    tn = newtn()
    fold = os.path.join(markersPath, tn)
    if markersconfig is not None:
        interf.loadConfiguration( markersConfig)  # such markersConfig is negative, i.e. mask outside the markers
    q =  interf.acquire_map()  # this is requested since the detector image has no processing to add the mask
    q = interf.into_full_frame(q)
    ima = interf.acquire_detector()
    ima = intensity_thresholding(ima, int_threshold=threshold)
    imamask = np.ones(ima.shape)
    imamask[ima < 0.6 * np.nanmean(ima)] = 0  # was 2x
    ima = np.ma.masked_array(ima, -1 * imamask + 1)
    # ima = np.ma.masked_array(ima, q.mask) #to be deleted
    ima = interf.into_full_frame(ima)
    os.mkdir(fold)
    interf.save_phasemap(fold, phasemapname, q)
    interf.save_phasemap(fold, fringesname, ima)
    print(tn)
    return tn


def loadMarkersData(tn):
    """
    The function opens a markers data folder and return the detector image
    Parameters
    ----------
    tn: string
        folder where data are saved
    Returns
    ----------
    img: masked array
        detector image
    """
    imgname = os.path.join(markersPath, tn, fringesname)
    img = opt.read_phasemap(imgname)  # img     = read_data.readFits_data(imgname)
    return img


def findMarkers(img, surfthresh=[0.3,1.5]):
    """
    This function find the markers in a detector image. The frame is supposed to be masked with a markers mask (individual mask diameters larger than actual markers size)
    Parameters
    ----------
    img: masked array
        masked detector image
    surfthresh: tuple
        a 2 elements tuple indicating the fraction (min and max) of expected markers area to identify the markers.

    Returns
    ----------
    mpos: array (2xn)
        markers position (same coordinate order as the frame
    """
    mpos = pa.rawMarkersPos(img)
    print('Markers detected, areal sizes are:')
    print(mpos["area"])
    npix = 3.14 * (markersDiam / 2) ** 2
    print('Searching for markers with expected area:',npix)
    #thresh = [np.fix((1-surfthresh) * npix),np.fix((1+surfthresh) * npix)]
    thresh = [np.fix((surfthresh[0]) * npix),np.fix((surfthresh[1]) * npix)]

    print('Filtering in the area range:',thresh[0],thresh[1])
    pos = pa.filterMarkersPos(mpos, thresh[0],thresh[1])
    mpos = np.array([pos[1, :], pos[0, :]])
    return mpos


def intensity_thresholding(ima, int_threshold=0.6):
    """
    The function masks a detector image according to a given intensity threshold vs mean value to identify the marker spots.
    Parameters
    ----------
    tn     :   str
        the Tracking number where the data are saved.
    int_threshold: float
        the threshold (vs mean value of the frame) to be used to zero the pixel in the frame
    Returns
    -------
    ima: masked array
        the new frame with zeroed pixels
    """
    
    imamask = np.ones(ima.shape)
    imamask[ima < 0.6 * np.nanmean(ima)] = 0  # was 2x
    ima = np.ma.masked_array(ima, -1 * imamask + 1)
    return ima

def readParCenter(tn=None):
    """
    This function read the file with marker pattern center
    Parameters
    ----------
    tn: string
        folder where data are saved
    Returns
    ----------
    parCenter: array
        parabola center (center of markers pattern)
    """
    if tn is None:
        z = sorted(os.listdir(markersPath))[-1]
        tn = z
        print("Using the last Tracknum: " + tn)

    filename = os.path.join(markersPath, tn, markcentername)
    config.read(filename)
    cc = config["PARABOLA"]
    parCenter = np.array(cc["center"])
    return parCenter





def findMarkersOrigin(pos):
    """
    This function finds the center of the markers pattern to allow identify the PAR position in the frame
    Parameters
    ----------
    pos: array (2xn)
        position of markers in the frame (same coordinate order as image)
    Returns
    ----------
    parC0: array (2x1)
        center of par
    """
    print('Searching the center of the markers pattern using the following list:')
    print(mlist1)
    figure()
    plot(pos[0,:],pos[1,:],'o')
    plot(pos[0,mlist1],pos[1,mlist1],'+')
    c0, axs0, r0 = pa._fitEllipse(
        pos[0, mlist1], pos[1, mlist1]
    )  # we use just the outer ring and swap coord
    c0 = np.real(c0)
    return c0


# how to find the M4 segment position in frame:
# Sc: segment center, coordinate of the central actuator in segment (defined)
# Scf: nominal position in the frame of the Sc posistion (this is defined by moving the truss to aim a given segment
# procedure: we acquire a number of actuators and measure their position in the frame (MAct);
# then we build the system with nominal coordinate (PAct) and measured ones (MAct).
# the current Scf_i is found with:
#   Scf_i = imgreg.marker_general_remap(MAct, PAct, Scf) (check the inputs)
