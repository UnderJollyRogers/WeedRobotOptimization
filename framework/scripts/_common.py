"""Shared paths and command-line options for the scripts."""
import argparse, json, os, sys, warnings
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
warnings.filterwarnings('ignore')
from delta_framework import params as prm  # noqa: E402

DATA = os.path.join(ROOT, 'data')


def setup(description):
    ap = argparse.ArgumentParser(description=description)
    ap.add_argument('--quick', action='store_true', help='coarser grids / fewer samples (for testing)')
    ap.add_argument('--no-joint-range', action='store_true',
                    help='ignore the actuated-joint range (reproduces the manuscript before the joint-range update)')
    ap.add_argument('--test-frame', choices=sorted(prm.TEST_FRAME_ROTATION_DEG), default=prm.TEST_FRAME,
                    help='frame of the commanded positions of the experiments (Figs. 7(b), 10; Table 4)')
    a = ap.parse_args()
    phi = np.radians(prm.TEST_FRAME_ROTATION_DEG[a.test_frame])
    a.test_rot = np.array([[np.cos(phi), -np.sin(phi), 0], [np.sin(phi), np.cos(phi), 0], [0, 0, 1]])
    a.test_tag = '' if a.test_frame == prm.TEST_FRAME else '_testframe-' + a.test_frame
    a.joint_range = None if a.no_joint_range else prm.JOINT_RANGE_DEG
    tag = 'no_joint_range' if a.no_joint_range else 'joint_range'
    a.results = os.path.join(ROOT, 'results', tag); a.figures = os.path.join(ROOT, 'figures', tag)
    os.makedirs(a.results, exist_ok=True); os.makedirs(a.figures, exist_ok=True)
    return a


def dump(obj, path):
    def conv(o):
        if isinstance(o, (np.floating,)): return float(o)
        if isinstance(o, (np.integer,)): return int(o)
        if isinstance(o, np.ndarray): return o.tolist()
        raise TypeError(type(o))
    with open(path, 'w') as f:
        json.dump(obj, f, indent=1, default=conv)


def load(path):
    with open(path) as f:
        return json.load(f)


def save_rows(path, rows, header):
    np.savetxt(path, np.asarray(rows), delimiter=',', header=','.join(header), comments='', fmt='%.6g')
