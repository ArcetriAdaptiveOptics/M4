import numpy as np
from m4.configuration.ott_parameters import  OttParameters
from m4.configuration import ott_status as ots
from scipy import ndimage



class OttFraming:

    def __init__(self, ott = None, interf = None):
        
        self.ott = ott
        self.interf = interf
        self.ott_pixscale = 0.00076
        self.ottfullframe_npix = 2048  #this is the default fullframe size.
        self.ott_out_margin = 1.3
        self.m4imapix =int(OttParameters.m4od / self.ott_pixscale*self.ott_out_margin)
        self.beampos   = opt_beam.Parabola(self.ott) if self.ott is not None else None
        self.beamangle = opt_beam.AngleRotator(self.ott) if self.ott is not None else None


    def acquire_fullm4(self):
        img = interf.acquire_full_frame()
        fullimg = ott2m4(img)
        return fullimg


    def ott2m4(self, img, beam_pos=None, tracknum_ottstatus=None):
        """
        """
        print('Warning! img shall be full-frame [2048,2048]')
        beampos, beamangle = self.unpack_pos( beam_pos, tracknum_ottstatus)
        beampos = np.fix(beampos/ self.ott_pixscale)
        npix = self.ottfullframe_npix
        nfullpix = self.m4imapix
        x0 = np.fix(nfullpix/2)-np.fix(npix/2)
        x1 = np.fix(nfullpix/2)+np.fix(npix/2)
        y0 = np.fix(nfullpix/2)-beampos -np.fix(npix/2)  ## !! doublecheck the sign of beampos
        y1 = np.fix(nfullpix/2)-beampos +np.fix(npix/2)  ## !! doublecheck the sign of beampos
        x0 = x0.astype(int)
        x1 = x1.astype(int)
        y0 = y0.astype(int)
        y1 = y1.astype(int)
        fullimg = np.ma.zeros([nfullpix, nfullpix])
        #fullimg[x0:x1,y0:y1] = img  ## add a +1??    
        fullimg[y0:y1,x0:x1] = img  ## add a +1??    

        fullimg = self._rotate(fullimg, -beamangle)
        return fullimg


    def m4_2ott(self,  fullimg, beam_pos=None, tracknum_ottstatus=None):
        """
        Reframe a "full" M4 image into an OTT frame, setting the geometry according to the given OTT configuration in terms of PAR position and angle
        
        !!! the logic here is that the ott positions may be passed as:
            - beam_pos [position; angle]  OR
            - tracknum_ottstatus, i.e. a tracknum containing a OTTStatus file and a CameraSettins file  OR
            - automatically if the class has been initialized with the OTT

        """
        m4img2use = fullimg.copy()
        beampos, beamangle = self.unpack_pos(beam_pos, tracknum_ottstatus)
        beampos = beampos/ self.ott_pixscale  #beampos = self.beamPos.getPosition()/self.ott_pixscale
        #beamangle=self.beamAngle.getPosition()
        npix = [self.ottfullframe_npix, self.ottfullframe_npix]
        ss = [self.m4imapix,self.m4imapix]
        simg = self._rotate(m4img2use, beamangle)
        y0 = np.fix(ss[0] / 2 - npix[0] / 2)
        y1 = np.fix(ss[0] / 2 + npix[0] / 2 - 1)
        x0 = np.fix(ss[1] / 2 - beampos - npix[1] / 2)
        x1 = np.fix(ss[1] / 2 - beampos + npix[1] / 2 - 1)
        x0 = x0.astype(int)
        x1 = x1.astype(int)
        y0 = y0.astype(int)
        y1 = y1.astype(int)
        simg = simg[x0 : x1 + 1, y0 : y1 + 1]
        return simg




    def _rotate(self, img, angle):
        img1 = ndimage.rotate(img, angle)
        s0 = np.shape(img)
        s1 = np.shape(img1)
        img1 = img1[
            int((s1[0] - s0[0]) / 2) : s0[0] + int((s1[0] - s0[0]) / 2),
            int((s1[1] - s0[1]) / 2) : s0[1] + int((s1[1] - s0[1]) / 2),
        ]
        return img1

    def unpack_pos(self, beam_pos=None, tracknum_ottstatus=None):

        if (beam_pos is not None and tracknum_ottstatus is not None):
            print('Warning! please provide a single input parameter!')
        if (beam_pos is None and tracknum_ottstatus is None):
            beam_pos = [self.beampos.trussGetPosition(),self.beamangle.AngleRotator.getPosition()] if self.ott is not None else None

        if beam_pos is not None:
            beampos = beam_pos[0]
            beamangle = beam_pos[1]
        if tracknum_ottstatus is not None:
            ottstat = ots.read_positions(tracknum_ottstatus)
            beampos = ottstat["OPT_AXIS"]
            beamAngle= ottstat["ROT_ANGLE"]  # !! double check! shall be implemented with opt_beam
        return [beampos, beamangle]

