# this module is used for testing the Zernike modes on full M4 pupil, with the partial visibility as in the OTT
# based on the OTT simulator
# refer to /home/m4/PyScript_backup/2025_runa/m4ima2ott.py


import opticalib as opt
from m4.utils import ott_image_lib

imgmap = ott_image_lib.OttFraming()

def fitZernikeM4():

        m4outradius = int(2.54/pxs/2)
        m4inradius = int(0.54/pxs/2)
        m4imapix = 4344

        cc=opt.ground.geometry.draw_circular_pupil([m4imapix,m4imapix],m4outradius,[int(m4imapix/2),int(m4imapix/2)])
        cc1 = opt.ground.geometry.draw_circular_pupil([m4imapix,m4imapix],m4inradius,[int(m4imapix/2),int(m4imapix/2)])
        m4ima = cc^cc1
        m4ima[int(m4imapix/2) - 10:int(m4imapix/2) + 10, :] = 0
        m4ima = m4ima.astype(int)   # Evitare il booleano
        m4ima = _rotate(m4ima, 60)*_rotate(m4ima,120)*m4ima
        beampos = 0.77
        beam_angle = 120
        ima2 = m42ott_test(beampos, beam_angle, m4ima)
        m4mask = -m4ima + 1
        m4img = np.ma.masked_array(m4mask+5.5, m4mask)
        zf = md.ZernikeFitter(m4img)
#        cc, mat = zf.fit(m4img,[1,2,3,4])
        zz = zf.makeSurface([1,2,3,4], m4img, mode='full-aperture', coeff=[0,0,0,1])# ,mat=mat)
        z2apply = m42ott_test(beampos, beam_angle, zz)
        z2apply = np.ma.masked_array(m42ott_test(beampos, beam_angle, zz), np.zeros([2000,2000]))
        img2flat= opticalib.analyzer.modeRebinner(z2apply,4)
        f.loadImage2Shape(img2flat)
        cmd = f.computeFlatCmd(222)
        plot(cmd[0:222],'o')


def m42ott(img, beampos, beamangle):
    """
        Transforms a "full" M4 frame into a OTT frame, setting the geometry according to the given OTT configuration in terms of PAR position and angle
    """
    m4img2use = img.copy()
    beampos = beampos/ pxs  #beampos = self.beamPos.getPosition()/self.ott_pixscale
    #beamangle=self.beamAngle.getPosition()
    npix = [2000,2000]
    ss = [4344,4344]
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
        from scipy import ndimage
        img1 = ndimage.rotate(img, angle)
        s0 = np.shape(img)
        s1 = np.shape(img1)
        img1 = img1[
            int((s1[0] - s0[0]) / 2) : s0[0] + int((s1[0] - s0[0]) / 2),
            int((s1[1] - s0[1]) / 2) : s0[1] + int((s1[1] - s0[1]) / 2),
        ]
        return img1


