from m4.configuration.ott_parameters import  OttParameters
from scipy import ndimage



class OttFraming:

    def __init__(self, ott = None, interf = None):
        
        self.ott = ott
        self.interf = interf
        self.ott_pixscale = 0.00076
        self.ottfullframe_npix = 2048  #this is the default fullframe size.
        self.ott_out_margin = 1.3
        self.m4imapix =int(OttParameters.m4od / self.ott_pixscale*self._ottOutMargin)
        self.beamPos   = opt_beam.Parabola(ott)
        self.beamAngle = opt_beam.AngleRotator(ott)


    def acquire_fullm4(self):
        img = interf.acquire_full_frame()
        fullimg = ott2m4(img)


    def ott2m4(self, img)

    def m4_2ott(self,  img, beam_pos=None, tracknum_ottstatus=None):
        """
        Reframe a "full" M4 image into an OTT frame, setting the geometry according to the given OTT configuration in terms of PAR position and angle
        
        !!! the logic here is that the ott positions may be passed as:
            - beam_pos [position; angle]  OR
            - tracknum_ottstatus, i.e. a tracknum containing a OTTStatus file and a CameraSettins file  OR
            - automatically if the class has been initialized with the OTT

        """
        m4img2use = img.copy()

        beampos = beampos/ self.ott_pixscale  #beampos = self.beamPos.getPosition()/self.ott_pixscale
        #beamangle=self.beamAngle.getPosition()
        npix = self.ottfullframe_npix
        ss = self.m4imapix
        simg = _rotate(m4img2use, beamangle)
        y0 = np.fix(ss[0] / 2 - npix[0] / 2)
        y1 = np.fix(ss[0] / 2 + npix[0] / 2 - 1)
        x0 = np.fix(ss[1] / 2 + beampos - npix[1] / 2)
        x1 = np.fix(ss[1] / 2 + beampos + npix[1] / 2 - 1)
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

