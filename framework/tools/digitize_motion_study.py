"""Digitize the CAD motion-study torque curves (Fig. 6 of Ref. [22], Motors 1-3) into
data/motion_study_cad_torque.csv.

The three charts are raster images embedded in the thesis article; extract them first, e.g.
    pdfimages -f 13 -l 13 -png WSPOD___MS_PAPER_TESIS_CORRECTIONS_4.pdf fig6
which gives fig6-000.png (Motor 1), fig6-002.png (Motor 2) and fig6-004.png (Motor 3). Then
    python tools/digitize_motion_study.py fig6-000.png fig6-002.png fig6-004.png

Calibration: the 9 horizontal grid lines (0-8 N*m) and the 22 vertical grid lines (0-16.8 s, 0.8-s steps)
are detected automatically and fitted linearly (residuals < 0.004 N*m and 0.004 s). The curve is traced by
colour; the median of the curve pixels in each pixel column is kept (resolution about 0.009 N*m and
0.007 s). The traces are resampled on a 5-ms grid.
"""
import os, sys
import numpy as np
from PIL import Image


def _lines(mask, axis, min_frac=0.5):
    s = mask.mean(axis=axis); idx = np.where(s > min_frac)[0]
    groups = np.split(idx, np.where(np.diff(idx) > 2)[0] + 1)
    return np.array([g.mean() for g in groups if len(g)])


def trace(path):
    a = np.asarray(Image.open(path).convert('RGB')).astype(int)
    R, G, B = a[..., 0], a[..., 1], a[..., 2]
    gray = (abs(R - G) < 8) & (abs(G - B) < 8) & (R > 180) & (R < 240)      # light grid lines
    line = (B - R > 40) & (B < 200) & (R < 120)                              # dark blue-green curve
    hy = _lines(gray, 1)[1:-1]; vx = _lines(gray, 0)[1:-1]                   # drop the chart border
    assert len(hy) == 9 and len(vx) == 22, 'grid not detected: %d x %d' % (len(hy), len(vx))
    ky = np.polyfit(hy, np.arange(8, -1, -1.0), 1); kx = np.polyfit(vx, np.arange(22) * 0.8, 1)
    t, tau = [], []
    for c in range(int(vx[0]), int(vx[-1]) + 1):
        rows = np.where(line[:, c])[0]
        if rows.size:
            t.append(np.polyval(kx, c)); tau.append(np.median(np.polyval(ky, rows)))
    return np.array(t), np.array(tau)


if __name__ == '__main__':
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    tg = np.round(np.arange(0, 16.8 + 1e-9, 0.005), 3)
    cols = [np.interp(tg, *trace(p)) for p in sys.argv[1:4]]
    out = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'data', 'motion_study_cad_torque.csv')
    with open(out, 'w') as f:
        f.write('t_s,motor1_Nm,motor2_Nm,motor3_Nm\n')
        for i, t in enumerate(tg):
            f.write('%.3f,%.3f,%.3f,%.3f\n' % (t, cols[0][i], cols[1][i], cols[2][i]))
    print('written', out)
