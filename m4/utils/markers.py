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


def measureMarkerPos(tn=None, threshold=[0.3,1.4], save=False, interf=None):
    #if tn is None:
        #tn = acquireMarkersData(interf)
    print(tn)
    img = loadMarkersData(tn)
    pos = findMarkers(img, surfthresh=threshold)
    imshow(img)
    plot(pos[0,:], pos[1,:],'+')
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
    Parameters
    ----------
    interf: interferometer object
        measurement file path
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
    '''
    '''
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



'''
def maskDetectorImage(img):
    """
    This function masks the detector image where the intensity is below a given threshold
    Parameters
    ----------
    img: masked array
        detector image
    Returns
    ----------
    imgout: masked array
        detector image masked where intensity is below threshold
    """
    mask = -1*img.mask+1
    imamask = np.ones(q.shape)
    imamask[ima <2*ima.mean()]=0
    ima = np.ma.masked_array(ima, -1*imamask+1)
    imgout = np.ma.masked_array(img, newmask)
    return imgout
'''

# how to find the M4 segment position in frame:
# Sc: segment center, coordinate of the central actuator in segment (defined)
# Scf: nominal position in the frame of the Sc posistion (this is defined by moving the truss to aim a given segment
# procedure: we acquire a number of actuators and measure their position in the frame (MAct);
# then we build the system with nominal coordinate (PAct) and measured ones (MAct).
# the current Scf_i is found with:
#   Scf_i = imgreg.marker_general_remap(MAct, PAct, Scf) (check the inputs)
