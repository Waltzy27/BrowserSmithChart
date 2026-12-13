import sys
import os
import math
import json
from datetime import datetime

# Force PyQtGraph to bind explicitly to PyQt6 (critical for PyInstaller / .exe builds)
os.environ["PYQTGRAPH_QT_LIB"] = "PyQt6"

import numpy as np
from scipy import signal, special
from scipy.optimize import brentq, least_squares

from PyQt6.QtWidgets import (
    QApplication, QMainWindow, QWidget, QVBoxLayout, QHBoxLayout,
    QGridLayout, QTabWidget, QGroupBox, QLabel, QDoubleSpinBox,
    QSpinBox, QComboBox, QPushButton, QFileDialog, QTableWidget,
    QTableWidgetItem, QHeaderView, QSplitter, QTextEdit, QCheckBox,
    QMessageBox
)
from PyQt6.QtCore import Qt
from PyQt6.QtGui import QColor
import pyqtgraph as pg

# Optional scikit-rf integration (with native fallback)
try:
    import skrf as rf
    HAS_SKRF = True
except ImportError:
    HAS_SKRF = False

# NumPy 1.x / 2.x compatibility for trapezoidal integration
_trapezoid = getattr(np, "trapezoid", getattr(np, "trapz", None))


# v18 numeric kernels. References and limitations are listed in RF_v18_CHANGELOG.md.
def albersheim_required_snr(n, pd=0.9, pfa=1e-6):
    if n < 1 or not 0 < pd < 1 or not 0 < pfa < 1:
        raise ValueError("Invalid Albersheim probabilities or pulse count")
    a, b = np.log(0.62 / pfa), np.log(pd / (1.0 - pd))
    return -5*np.log10(n)+(6.2+4.54/np.sqrt(n+0.44))*np.log10(a+0.12*a*b+1.7*b)


def loaded_nodal_s(Y, z0, nports):
    """Solve all internal nodes with matched port loads; no singular internal Schur inverse."""
    mat = np.array(Y, dtype=complex, copy=True)
    mat[:nports, :nports] += np.eye(nports) / z0
    rhs = np.zeros((len(Y), nports), complex)
    rhs[:nports] = 2*np.eye(nports)/np.sqrt(z0)
    v = np.linalg.solve(mat, rhs)
    return v[:nports]/np.sqrt(z0)-np.eye(nports)


def l_match_solutions(rs, rl, xl):
    if rs <= 0 or rl <= 0:
        raise ValueError("L-match requires positive resistances")
    if np.isclose(rs, rl, rtol=1e-12, atol=0):
        return [(-xl, 0.0, True)]
    sols = []
    if rl > rs:
        root = np.sqrt(rl/rs*(rl*rl+xl*xl-rs*rl))
        for sg in (1, -1):
            b = (xl+sg*root)/(rl*rl+xl*xl)
            # Zin = jX + 1/(G+j(Bload+B)); avoid algebraic 0/0 at B*XL=1.
            yp = 1/(rl+1j*xl)+1j*b
            x = -(1/yp).imag
            sols.append((float(x), float(b), True))
    else:
        root = np.sqrt(rl*(rs-rl))
        for sg in (1,-1):
            sols.append((sg*root-xl, sg*np.sqrt((rs-rl)/rl)/rs, False))
    return sols


def pll_filter_values(fc, pm, kp, kv, n, third=False, pole_ratio=5.):
    """Fit actual loaded filter to unity gain and PM; fixed C3/C2 allocation (not a unique optimum)."""
    wc=2*np.pi*fc
    pmd=min(82.,pm+(np.degrees(np.arctan(1/pole_ratio)) if third else 0))
    gamma=np.tan(np.pi/4+np.deg2rad(pmd)/2)
    ct=kp*kv/(n*wc*wc)*gamma/(np.sqrt(1+1/pole_ratio**2) if third else 1)
    c2=ct/gamma**2; c1=ct-c2; r1=gamma/(wc*c1)
    def vals(v):
        r,c,c2_=np.exp(v)
        c3_=0.2*c2_ if third else 0.
        r3_=1/(pole_ratio*wc*c3_) if third else 0.
        return r,c,c2_,r3_,c3_
    def resid(v):
        r,c,c2_,r3_,c3_=vals(v)
        z,_,_=pll_filter_response(1j*wc,r,c,c2_,r3_,c3_)
        g=kp*kv*z/(n*1j*wc)
        phase=np.angle(g,deg=True)
        if phase>0:phase-=360
        return [np.log(abs(g)), np.deg2rad(phase+180-pm)]
    sol=least_squares(resid,np.log([r1,c1,c2]),max_nfev=400,xtol=1e-12,ftol=1e-12,gtol=1e-12)
    if not sol.success or np.linalg.norm(resid(sol.x))>1e-6:
        raise ValueError("Requested loaded PLL filter targets are infeasible")
    return vals(sol.x)


def pll_filter_response(s,r1,c1,c2,r3=0.,c3=0.):
    """Transimpedance and exact R1/R3 voltage-noise transfers, including filter loading."""
    s=np.asarray(s,dtype=complex)
    za=r1+1/(s*c1)
    if c3<=0:
        z=1/(1/za+s*c2)
        return z,z/za,np.zeros_like(s)
    # Batch 2-node nodal solution; R1 Norton noise source is e1/za into node A.
    shape=s.shape
    y=np.zeros(shape+(2,2),complex)
    y[...,0,0]=1/za+s*c2+1/r3
    y[...,1,1]=s*c3+1/r3
    y[...,0,1]=y[...,1,0]=-1/r3
    rhs=np.zeros(shape+(2,3),complex)
    rhs[...,0,0]=1.; rhs[...,0,1]=1/za
    rhs[...,0,2]=-1/r3; rhs[...,1,2]=1/r3
    v=np.linalg.solve(y,rhs)
    return v[...,1,0],v[...,1,1],v[...,1,2]


def contiguous_hpbw(angles, power):
    i=int(np.argmax(power)); peak=power[i];lo=hi=i
    if peak<=0:return float('nan')
    threshold=peak/2
    while lo>0 and power[lo-1]>=threshold:lo-=1
    while hi<len(power)-1 and power[hi+1]>=threshold:hi+=1
    left=angles[lo] if lo==0 else np.interp(threshold,[power[lo-1],power[lo]],[angles[lo-1],angles[lo]])
    right=angles[hi] if hi==len(power)-1 else np.interp(threshold,[power[hi+1],power[hi]],[angles[hi+1],angles[hi]])
    return float(right-left)

# Configure PyQtGraph appearance
pg.setConfigOptions(antialias=True, background='#121418', foreground='#d8dee9')


class RFMasterSuite(QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle("RF Master Suite v18 — Validated Calculations / Explicit Model Limits")
        self.resize(1560, 960)
        self.apply_dark_theme()

        # Central Tab Widget
        self.tabs = QTabWidget()
        self.setCentralWidget(self.tabs)

        # Initialize all 17 RF Engineering Modules
        self.init_tab_network()
        self.init_tab_chain()
        self.init_tab_tline()
        self.init_tab_propagation()
        self.init_tab_modulation()
        self.init_tab_filters()
        self.init_tab_phased_array()
        self.init_tab_radar()
        self.init_tab_mixer_spurs()
        self.init_tab_amp_stability()
        self.init_tab_power_amp()
        self.init_tab_oscillator()
        self.init_tab_pll()
        self.init_tab_stab_bias()
        self.init_tab_nonlinear_imd()
        self.init_tab_dist_couplers()
        self.init_tab_utilities_workspace()

        # Snapshot initial default workspace state for one-click reset
        self._default_workspace = self.collect_workspace_state()

    def apply_dark_theme(self):
        self.setStyleSheet("""
            QMainWindow, QWidget {
                background-color: #1a1d24;
                color: #e5e9f0;
                font-family: 'Segoe UI', Arial, sans-serif;
                font-size: 12px;
            }
            QTabWidget::pane {
                border: 1px solid #3b4252;
                background: #1a1d24;
            }
            QTabBar::tab {
                background: #2e3440;
                color: #d8dee9;
                padding: 7px 11px;
                margin-right: 2px;
                border-top-left-radius: 4px;
                border-top-right-radius: 4px;
                font-weight: bold;
            }
            QTabBar::tab:selected {
                background: #5e81ac;
                color: #ffffff;
            }
            QGroupBox {
                border: 1px solid #3b4252;
                border-radius: 5px;
                margin-top: 10px;
                padding-top: 12px;
                font-weight: bold;
                color: #88c0d0;
            }
            QGroupBox::title {
                subcontrol-origin: margin;
                left: 10px;
                padding: 0 5px;
            }
            QPushButton {
                background-color: #4c566a;
                color: #eceff4;
                border: 1px solid #5e81ac;
                padding: 6px 12px;
                border-radius: 4px;
                font-weight: bold;
            }
            QPushButton:hover {
                background-color: #5e81ac;
            }
            QDoubleSpinBox, QSpinBox, QComboBox {
                background-color: #2e3440;
                color: #eceff4;
                border: 1px solid #4c566a;
                padding: 3px 6px;
                border-radius: 3px;
            }
            QTableWidget {
                background-color: #242933;
                gridline-color: #3b4252;
                color: #eceff4;
            }
            QHeaderView::section {
                background-color: #2e3440;
                color: #88c0d0;
                padding: 4px;
                border: 1px solid #3b4252;
                font-weight: bold;
            }
            QTextEdit {
                background-color: #121418;
                color: #a3be8c;
                border: 1px solid #3b4252;
                font-family: 'Consolas', monospace;
                font-size: 11px;
            }
        """)

    # =========================================================================
    # TAB 1: TOUCHSTONE (.S1P / .S2P) & SYNTHETIC NETWORK ANALYZER
    # =========================================================================
    def init_tab_network(self):
        tab = QWidget()
        layout = QHBoxLayout(tab)
        splitter = QSplitter(Qt.Orientation.Horizontal)
        layout.addWidget(splitter)

        ctrl_widget = QWidget()
        ctrl_layout = QVBoxLayout(ctrl_widget)

        file_grp = QGroupBox("Touchstone File (.s1p / .s2p)")
        fl = QVBoxLayout(file_grp)
        self.lbl_s2p_status = QLabel("Mode: Synthetic Parametric RLC-TLine Model")
        self.lbl_s2p_status.setWordWrap(True)
        btn_load = QPushButton("Load .s1p / .s2p Touchstone File")
        btn_load.clicked.connect(self.load_touchstone_file)
        btn_export = QPushButton("Export Current Network to .s2p")
        btn_export.clicked.connect(self.export_touchstone_file)
        btn_synth = QPushButton("Use Synthetic Network Generator")
        btn_synth.clicked.connect(self.use_synthetic_network)
        fl.addWidget(self.lbl_s2p_status)
        fl.addWidget(btn_load)
        fl.addWidget(btn_export)
        fl.addWidget(btn_synth)
        ctrl_layout.addWidget(file_grp)

        synth_grp = QGroupBox("Synthetic 2-Port Parameters (Editable)")
        sl = QGridLayout(synth_grp)

        self.sp_net_fstart = self.make_dspin(10.0, 0.1, 100000.0, 10.0, " MHz")
        self.sp_net_fstop = self.make_dspin(6000.0, 1.0, 100000.0, 100.0, " MHz")
        self.sp_net_pts = self.make_spin(401, 21, 5001, 50)
        self.sp_net_z0 = self.make_dspin(50.0, 1.0, 1000.0, 1.0, " Ω")
        self.sp_net_R = self.make_dspin(2.5, 0.0, 5000.0, 0.5, " Ω (Series R)")
        self.sp_net_L = self.make_dspin(4.2, 0.0, 10000.0, 0.5, " nH (Series L)")
        self.sp_net_C = self.make_dspin(1.8, 0.0, 10000.0, 0.2, " pF (Shunt C)")
        self.sp_net_tl_z = self.make_dspin(65.0, 5.0, 500.0, 1.0, " Ω (Line Zc)")
        self.sp_net_tl_l = self.make_dspin(12.0, 0.0, 1000.0, 1.0, " mm (Line Len)")
        self.sp_net_eeff = self.make_dspin(2.25, 1.0, 100.0, 0.05, " (Line effective permittivity)")

        params = [
            ("Start Freq:", self.sp_net_fstart),
            ("Stop Freq:", self.sp_net_fstop),
            ("Freq Points:", self.sp_net_pts),
            ("Ref Z0:", self.sp_net_z0),
            ("Series R:", self.sp_net_R),
            ("Series L:", self.sp_net_L),
            ("Shunt C:", self.sp_net_C),
            ("T-Line Zc:", self.sp_net_tl_z),
            ("T-Line Length:", self.sp_net_tl_l),
            ("Line eps_eff:", self.sp_net_eeff),
        ]
        for idx, (label, widget) in enumerate(params):
            sl.addWidget(QLabel(label), idx, 0)
            sl.addWidget(widget, idx, 1)
            widget.valueChanged.connect(self.update_network_analysis)

        ctrl_layout.addWidget(synth_grp)

        trace_grp = QGroupBox("Traces & Frequency Marker")
        tl = QGridLayout(trace_grp)
        self.cb_s11 = QCheckBox("S11")
        self.cb_s21 = QCheckBox("S21")
        self.cb_s12 = QCheckBox("S12")
        self.cb_s22 = QCheckBox("S22")
        for cb in (self.cb_s11, self.cb_s21, self.cb_s12, self.cb_s22):
            cb.setChecked(True)
            cb.stateChanged.connect(self.plot_network_data)

        tl.addWidget(self.cb_s11, 0, 0)
        tl.addWidget(self.cb_s21, 0, 1)
        tl.addWidget(self.cb_s12, 1, 0)
        tl.addWidget(self.cb_s22, 1, 1)

        self.sp_marker_freq = self.make_dspin(2400.0, 0.1, 100000.0, 50.0, " MHz")
        self.sp_marker_freq.valueChanged.connect(self.plot_network_data)
        tl.addWidget(QLabel("Marker Freq:"), 2, 0)
        tl.addWidget(self.sp_marker_freq, 2, 1)
        ctrl_layout.addWidget(trace_grp)

        self.txt_net_readout = QTextEdit()
        self.txt_net_readout.setReadOnly(True)
        ctrl_layout.addWidget(self.txt_net_readout)

        plot_widget = QWidget()
        plot_layout = QGridLayout(plot_widget)

        self.plt_s_mag = pg.PlotWidget(title="S-Parameters Magnitude (dB)")
        self.plt_s_mag.setLabel('bottom', 'Frequency', units='MHz')
        self.plt_s_mag.setLabel('left', 'Magnitude', units='dB')
        self.plt_s_mag.showGrid(x=True, y=True, alpha=0.3)
        self.plt_s_mag.addLegend()

        self.plt_s_phase = pg.PlotWidget(title="S-Parameters Phase (deg)")
        self.plt_s_phase.setLabel('bottom', 'Frequency', units='MHz')
        self.plt_s_phase.setLabel('left', 'Phase', units='deg')
        self.plt_s_phase.showGrid(x=True, y=True, alpha=0.3)

        self.plt_smith = pg.PlotWidget(title="Interactive Smith Chart (S11 & S22)")
        self.plt_smith.setAspectLocked(True)
        self.plt_smith.setXRange(-1.15, 1.15)
        self.plt_smith.setYRange(-1.15, 1.15)
        self.plt_smith.hideAxis('bottom')
        self.plt_smith.hideAxis('left')

        self.plt_vswr = pg.PlotWidget(title="Port 1 & Port 2 VSWR")
        self.plt_vswr.setLabel('bottom', 'Frequency', units='MHz')
        self.plt_vswr.setLabel('left', 'VSWR')
        self.plt_vswr.showGrid(x=True, y=True, alpha=0.3)

        plot_layout.addWidget(self.plt_s_mag, 0, 0)
        plot_layout.addWidget(self.plt_smith, 0, 1)
        plot_layout.addWidget(self.plt_s_phase, 1, 0)
        plot_layout.addWidget(self.plt_vswr, 1, 1)

        splitter.addWidget(ctrl_widget)
        splitter.addWidget(plot_widget)
        splitter.setSizes([380, 1100])

        self.tabs.addTab(tab, "1. Touchstone & Smith")

        self.net_mode = "synthetic"
        self.net_freqs_mhz = None
        self.net_s = None
        self.net_z0 = 50.0
        self.update_network_analysis()

    def use_synthetic_network(self):
        self.net_mode = "synthetic"
        self.lbl_s2p_status.setText("Mode: Synthetic Parametric RLC-TLine Model")
        self.update_network_analysis()

    def update_network_analysis(self):
        if self.net_mode != "synthetic":
            return
        f_start = self.sp_net_fstart.value()
        f_stop = max(f_start + 1.0, self.sp_net_fstop.value())
        pts = self.sp_net_pts.value()
        z0 = self.sp_net_z0.value()
        R = self.sp_net_R.value()
        L = self.sp_net_L.value() * 1e-9
        C = self.sp_net_C.value() * 1e-12
        zc = self.sp_net_tl_z.value()
        tl_len = self.sp_net_tl_l.value() * 1e-3

        freqs_mhz = np.linspace(f_start, f_stop, pts)
        f_hz = freqs_mhz * 1e6
        w = 2.0 * np.pi * f_hz

        Z_ser = R + 1j * w * L
        Y_shu = 1j * w * C
        beta_l = w * tl_len * np.sqrt(self.sp_net_eeff.value()) / 299792458.0

        s_matrix = np.zeros((pts, 2, 2), dtype=complex)
        for i in range(pts):
            A1 = np.array([[1.0, Z_ser[i]], [0.0, 1.0]], dtype=complex)
            A2 = np.array([[1.0, 0.0], [Y_shu[i], 1.0]], dtype=complex)
            bl = beta_l[i]
            A3 = np.array([
                [np.cos(bl), 1j * zc * np.sin(bl)],
                [1j * np.sin(bl) / zc, np.cos(bl)]
            ], dtype=complex)

            ABCD = A1 @ A2 @ A3
            A, B, C_el, D = ABCD[0, 0], ABCD[0, 1], ABCD[1, 0], ABCD[1, 1]
            denom = A + B / z0 + C_el * z0 + D
            s11 = (A + B / z0 - C_el * z0 - D) / denom
            s21 = 2.0 / denom
            s12 = 2.0 * (A * D - B * C_el) / denom
            s22 = (-A + B / z0 - C_el * z0 + D) / denom
            s_matrix[i] = [[s11, s12], [s21, s22]]

        self.net_freqs_mhz = freqs_mhz
        self.net_s = s_matrix
        self.net_z0 = z0
        self.plot_network_data()

    def load_touchstone_file(self):
        path, _ = QFileDialog.getOpenFileName(
            self, "Open Touchstone File", "", "Touchstone Files (*.s1p *.s2p *.S1P *.S2P);;All Files (*)"
        )
        if not path:
            return
        try:
            if HAS_SKRF:
                ntwk = rf.Network(path)
                if ntwk.nports not in (1,2):
                    raise ValueError("Only 1-port and 2-port networks are supported")
                # Renormalize nonuniform/complex references to a documented real 50-ohm reference.
                if np.any(np.imag(ntwk.z0) != 0) or not np.allclose(ntwk.z0, ntwk.z0[0,0]):
                    ntwk=ntwk.copy()
                    ntwk.renormalize(50.0)
                self.net_freqs_mhz = ntwk.f / 1e6
                self.net_z0 = float(np.real(ntwk.z0[0, 0]))
                if ntwk.nports == 1:
                    s = np.zeros((len(self.net_freqs_mhz), 2, 2), dtype=complex)
                    s[:, 0, 0] = ntwk.s[:, 0, 0]
                    self.net_s = s
                else:
                    self.net_s = ntwk.s[:, :2, :2]
            else:
                self.net_freqs_mhz, self.net_s, self.net_z0 = self.parse_touchstone_fallback(path)

            self.net_mode = "file"
            self.lbl_s2p_status.setText(f"Loaded: {os.path.basename(path)} (Z0={self.net_z0:.1f} Ω)")
            self.plot_network_data()
        except Exception as e:
            QMessageBox.critical(self, "Import Error", f"Failed to load Touchstone file:\n{str(e)}")

    def parse_touchstone_fallback(self, filepath):
        """Strict Touchstone 1.x S/MA,DB,RI subset; install scikit-rf for other formats."""
        nports=2 if filepath.lower().endswith('.s2p') else 1
        cols=9 if nports==2 else 3
        mult,fmt,z0=1e3,'MA',50.
        rows=[]; pending=[]; last=-np.inf
        with open(filepath,encoding='utf-8-sig') as f:
            for line in f:
                line=line.split('!')[0].strip()
                if not line:continue
                if line.startswith('['):
                    raise ValueError("Touchstone 2.x requires scikit-rf; native reader supports 1.x only")
                if line.startswith('#'):
                    tokens=line[1:].upper().split()
                    if any(x in tokens for x in ('Y','Z','H','G')):
                        raise ValueError("Native reader accepts S parameters only; install scikit-rf")
                    for i,tok in enumerate(tokens):
                        if tok in ('HZ','KHZ','MHZ','GHZ'):mult={'HZ':1e-6,'KHZ':1e-3,'MHZ':1.,'GHZ':1e3}[tok]
                        elif tok in ('MA','DB','RI'):fmt=tok
                        elif tok=='R':z0=float(tokens[i+1])
                    continue
                vals=[float(v.replace('D','E').replace('d','e')) for v in line.split()]
                # A 5-value line could be a valid wrapped network record. Never guess noise data.
                if nports==2 and len(vals)==5 and not pending:
                    raise ValueError("Ambiguous wrapped/noise Touchstone data; install scikit-rf to read safely")
                pending.extend(vals)
                while len(pending)>=cols:
                    row,pending=pending[:cols],pending[cols:]
                    if row[0]<=last:
                        raise ValueError("Nonincreasing network frequency or trailing noise block; use scikit-rf")
                    last=row[0];rows.append(row)
        if pending or not rows or z0<=0:
            raise ValueError("Incomplete/invalid Touchstone network data")
        data=np.asarray(rows,float)
        if not np.all(np.isfinite(data)):raise ValueError("Nonfinite Touchstone data")
        v1,v2=data[:,1::2],data[:,2::2]
        if fmt=='RI':c=v1+1j*v2
        else:c=(10**(v1/20) if fmt=='DB' else v1)*np.exp(1j*np.deg2rad(v2))
        sm=np.zeros((len(data),2,2),complex)
        sm[:,0,0]=c[:,0]
        if nports==2:sm[:,1,0],sm[:,0,1],sm[:,1,1]=c[:,1],c[:,2],c[:,3]
        return data[:,0]*mult,sm,z0

    def export_touchstone_file(self):
        if self.net_freqs_mhz is None or self.net_s is None:
            return
        path, _ = QFileDialog.getSaveFileName(self, "Save .s2p File", "network_export.s2p", "Touchstone (*.s2p)")
        if not path:
            return
        try:
            with open(path, 'w') as f:
                f.write("! Exported by All-in-One RF Engineering Suite\n")
                f.write(f"# MHZ S MA R {self.net_z0:.2f}\n")
                for i, fm in enumerate(self.net_freqs_mhz):
                    s11 = self.net_s[i, 0, 0]
                    s21 = self.net_s[i, 1, 0]
                    s12 = self.net_s[i, 0, 1]
                    s22 = self.net_s[i, 1, 1]
                    f.write(
                        f"{fm:.6f} "
                        f"{np.abs(s11):.6f} {np.angle(s11, deg=True):.4f} "
                        f"{np.abs(s21):.6f} {np.angle(s21, deg=True):.4f} "
                        f"{np.abs(s12):.6f} {np.angle(s12, deg=True):.4f} "
                        f"{np.abs(s22):.6f} {np.angle(s22, deg=True):.4f}\n"
                    )
            QMessageBox.information(self, "Export Complete", f"Saved Touchstone file to:\n{path}")
        except Exception as e:
            QMessageBox.critical(self, "Export Failed", str(e))

    def draw_smith_grid(self, plot_widget):
        grid_pen = pg.mkPen(color=(90, 105, 125), width=1, style=Qt.PenStyle.DotLine)
        outer_pen = pg.mkPen(color=(160, 175, 195), width=1.5)
        theta = np.linspace(0, 2 * np.pi, 250)

        plot_widget.plot(np.cos(theta), np.sin(theta), pen=outer_pen)
        plot_widget.plot([-1.0, 1.0], [0.0, 0.0], pen=grid_pen)

        for r in [0.2, 0.5, 1.0, 2.0, 5.0]:
            cx = r / (1.0 + r)
            rad = 1.0 / (1.0 + r)
            plot_widget.plot(cx + rad * np.cos(theta), rad * np.sin(theta), pen=grid_pen)

        for x in [0.2, -0.2, 0.5, -0.5, 1.0, -1.0, 2.0, -2.0, 5.0, -5.0]:
            cx, cy = 1.0, 1.0 / x
            rad = abs(1.0 / x)
            ang = np.linspace(0, 2 * np.pi, 400)
            px = cx + rad * np.cos(ang)
            py = cy + rad * np.sin(ang)
            mask = (px ** 2 + py ** 2) <= 1.002
            px[~mask] = np.nan
            py[~mask] = np.nan
            plot_widget.plot(px, py, pen=grid_pen)

    def plot_network_data(self):
        if self.net_freqs_mhz is None or self.net_s is None:
            return

        f = self.net_freqs_mhz
        s = self.net_s
        eps = 1e-15

        self.plt_s_mag.clear()
        self.plt_s_phase.clear()
        self.plt_smith.clear()
        self.plt_vswr.clear()
        self.draw_smith_grid(self.plt_smith)

        traces = [
            ("S11", self.cb_s11.isChecked(), s[:, 0, 0], '#ff6b6b'),
            ("S21", self.cb_s21.isChecked(), s[:, 1, 0], '#51cf66'),
            ("S12", self.cb_s12.isChecked(), s[:, 0, 1], '#fcc419'),
            ("S22", self.cb_s22.isChecked(), s[:, 1, 1], '#339af0')
        ]

        for name, enabled, data, color in traces:
            if enabled:
                pen = pg.mkPen(color=color, width=2)
                mag_db = 20.0 * np.log10(np.maximum(np.abs(data), eps))
                phase_deg = np.angle(data, deg=True)
                self.plt_s_mag.plot(f, mag_db, pen=pen, name=name)
                self.plt_s_phase.plot(f, phase_deg, pen=pen, name=name)

                if name in ("S11", "S22"):
                    self.plt_smith.plot(np.real(data), np.imag(data), pen=pen, name=name)
                    gamma = np.minimum(np.abs(data), 0.995)
                    vswr = (1.0 + gamma) / (1.0 - gamma)
                    self.plt_vswr.plot(f, vswr, pen=pen, name=f"VSWR ({name})")

        f_mark = self.sp_marker_freq.value()
        idx = int(np.argmin(np.abs(f - f_mark)))
        fm_actual = f[idx]
        s11_m = s[idx, 0, 0]
        s21_m = s[idx, 1, 0]
        s22_m = s[idx, 1, 1]

        self.plt_smith.plot(
            [np.real(s11_m)], [np.imag(s11_m)],
            pen=None, symbol='o', symbolSize=10, symbolBrush='#ff6b6b'
        )
        self.plt_s_mag.addLine(x=fm_actual, pen=pg.mkPen('#e5e9f0', width=1, style=Qt.PenStyle.DashLine))

        z_in = self.net_z0 * (1.0 + s11_m) / (1.0 - s11_m + 1e-12)
        g_m = min(abs(s11_m), 0.9999)
        vswr_m = (1.0 + g_m) / (1.0 - g_m)

        self.txt_net_readout.setText(
            f"=== MARKER @ {fm_actual:.2f} MHz ===\n"
            f"Ref Z0    : {self.net_z0:.2f} Ω\n"
            f"S11       : {20*np.log10(max(abs(s11_m), eps)):.2f} dB  ∠ {np.angle(s11_m, deg=True):.1f}°\n"
            f"S21       : {20*np.log10(max(abs(s21_m), eps)):.2f} dB  ∠ {np.angle(s21_m, deg=True):.1f}°\n"
            f"S22       : {20*np.log10(max(abs(s22_m), eps)):.2f} dB  ∠ {np.angle(s22_m, deg=True):.1f}°\n"
            f"VSWR (P1) : {vswr_m:.2f} : 1\n"
            f"Zin (P1)  : {np.real(z_in):.2f} {'+' if np.imag(z_in)>=0 else '-'} j{abs(np.imag(z_in)):.2f} Ω"
        )

    # =========================================================================
    # TAB 2: CASCADED RF CHAIN BUDGET ANALYZER
    # =========================================================================
    def init_tab_chain(self):
        tab = QWidget()
        layout = QVBoxLayout(tab)

        top_split = QSplitter(Qt.Orientation.Horizontal)

        sys_grp = QGroupBox("System Input Parameters")
        sys_l = QGridLayout(sys_grp)
        self.sp_ch_pin = self.make_dspin(-65.0, -170.0, 50.0, 1.0, " dBm")
        self.sp_ch_bw = self.make_dspin(20.0, 0.001, 10000.0, 1.0, " MHz")
        self.sp_ch_temp = self.make_dspin(290.0, 10.0, 1000.0, 5.0, " K")

        sys_l.addWidget(QLabel("Input Power (Pin):"), 0, 0)
        sys_l.addWidget(self.sp_ch_pin, 0, 1)
        sys_l.addWidget(QLabel("Channel Bandwidth:"), 1, 0)
        sys_l.addWidget(self.sp_ch_bw, 1, 1)
        sys_l.addWidget(QLabel("System Temp (T0):"), 2, 0)
        sys_l.addWidget(self.sp_ch_temp, 2, 1)

        for w in (self.sp_ch_pin, self.sp_ch_bw, self.sp_ch_temp):
            w.valueChanged.connect(self.update_chain_analysis)

        btn_add = QPushButton("+ Add Component Stage")
        btn_add.clicked.connect(self.add_chain_stage)
        btn_rem = QPushButton("- Remove Selected Stage")
        btn_rem.clicked.connect(self.remove_chain_stage)
        sys_l.addWidget(btn_add, 3, 0, 1, 2)
        sys_l.addWidget(btn_rem, 4, 0, 1, 2)

        self.txt_chain_summary = QTextEdit()
        self.txt_chain_summary.setReadOnly(True)
        sys_l.addWidget(self.txt_chain_summary, 5, 0, 1, 2)

        tbl_grp = QGroupBox("Cascaded RF Stages (Double-click cells to edit individual components)")
        tbl_l = QVBoxLayout(tbl_grp)
        self.tbl_chain = QTableWidget(0, 6)
        self.tbl_chain.setHorizontalHeaderLabels([
            "Stage Name", "Type", "Gain (dB)", "Noise Figure (dB)", "OIP3 (dBm)", "OP1dB (dBm)"
        ])
        self.tbl_chain.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.Stretch)
        tbl_l.addWidget(self.tbl_chain)

        default_stages = [
            ("RF Coax Feed", "Cable", -1.2, 1.2, 99.0, 99.0),
            ("Pre-Select BPF", "Filter", -2.0, 2.0, 90.0, 90.0),
            ("Low Noise Amp", "LNA", 18.5, 1.4, 28.0, 16.0),
            ("Downconverter", "Mixer", -6.5, 7.0, 22.0, 10.0),
            ("IF SAW Filter", "Filter", -3.0, 3.0, 85.0, 85.0),
            ("IF Gain Block", "Amplifier", 22.0, 3.5, 33.0, 20.0),
        ]
        self.tbl_chain.blockSignals(True)
        for row_data in default_stages:
            self.insert_stage_row(*row_data)
        self.tbl_chain.blockSignals(False)
        self.tbl_chain.itemChanged.connect(self.update_chain_analysis)

        top_split.addWidget(sys_grp)
        top_split.addWidget(tbl_grp)
        top_split.setSizes([380, 1100])

        plt_split = QSplitter(Qt.Orientation.Horizontal)
        self.plt_chain_gain = pg.PlotWidget(title="Cumulative Gain, Noise Figure & OIP3 Across Stages")
        self.plt_chain_gain.setLabel('bottom', 'Stage Index')
        self.plt_chain_gain.setLabel('left', 'Value (dB / dBm)')
        self.plt_chain_gain.showGrid(x=True, y=True, alpha=0.3)
        self.plt_chain_gain.addLegend()

        self.plt_chain_power = pg.PlotWidget(title="Signal Power, Noise Floor, OP1dB & SNR Across Stages")
        self.plt_chain_power.setLabel('bottom', 'Stage Index')
        self.plt_chain_power.setLabel('left', 'Level (dBm / dB)')
        self.plt_chain_power.showGrid(x=True, y=True, alpha=0.3)
        self.plt_chain_power.addLegend()

        plt_split.addWidget(self.plt_chain_gain)
        plt_split.addWidget(self.plt_chain_power)

        layout.addWidget(top_split, stretch=5)
        layout.addWidget(plt_split, stretch=5)

        self.tabs.addTab(tab, "2. Cascaded RF Chain")
        self.update_chain_analysis()

    def insert_stage_row(self, name, ctype, gain, nf, oip3, op1db):
        r = self.tbl_chain.rowCount()
        self.tbl_chain.insertRow(r)
        vals = [name, ctype, f"{gain:.2f}", f"{nf:.2f}", f"{oip3:.2f}", f"{op1db:.2f}"]
        for c, val in enumerate(vals):
            self.tbl_chain.setItem(r, c, QTableWidgetItem(val))

    def add_chain_stage(self):
        self.tbl_chain.blockSignals(True)
        self.insert_stage_row("New Stage", "Amplifier", 10.0, 3.0, 25.0, 15.0)
        self.tbl_chain.blockSignals(False)
        self.update_chain_analysis()

    def remove_chain_stage(self):
        row = self.tbl_chain.currentRow()
        if row < 0:
            row = self.tbl_chain.rowCount() - 1
        if row >= 0 and self.tbl_chain.rowCount() > 1:
            self.tbl_chain.removeRow(row)
            self.update_chain_analysis()

    def update_chain_analysis(self):
        n = self.tbl_chain.rowCount()
        if n == 0:
            return

        names, gains_db, nfs_db, oip3_dbm, op1db_dbm = [], [], [], [], []
        for r in range(n):
            try:
                names.append(self.tbl_chain.item(r, 0).text())
                gains_db.append(float(self.tbl_chain.item(r, 2).text()))
                nfs_db.append(max(0.01, float(self.tbl_chain.item(r, 3).text())))
                oip3_dbm.append(float(self.tbl_chain.item(r, 4).text()))
                op1db_dbm.append(float(self.tbl_chain.item(r, 5).text()))
            except (ValueError, AttributeError):
                return

        pin = self.sp_ch_pin.value()
        bw_hz = self.sp_ch_bw.value() * 1e6
        t0 = self.sp_ch_temp.value()
        k_boltz = 1.380649e-23
        in_noise_dbm = 10.0 * np.log10(k_boltz * t0 * bw_hz * 1000.0)

        cum_gain = np.zeros(n)
        cum_nf = np.zeros(n)
        cum_oip3 = np.zeros(n)
        cum_op1db = np.zeros(n)
        sig_power = np.zeros(n)
        snr_out = np.zeros(n)

        f_total = 10.0 ** (nfs_db[0] / 10.0)
        g_lin_prod = 10.0 ** (gains_db[0] / 10.0)

        for i in range(n):
            if i == 0:
                cum_gain[i] = gains_db[0]
                cum_nf[i] = nfs_db[0]
                cum_oip3[i] = oip3_dbm[0]
                cum_op1db[i] = op1db_dbm[0]
            else:
                cum_gain[i] = cum_gain[i - 1] + gains_db[i]
                f_i = 10.0 ** (nfs_db[i] / 10.0)
                f_total = f_total + (f_i - 1.0) / max(g_lin_prod, 1e-20)
                cum_nf[i] = 10.0 * np.log10(f_total)
                g_lin_prod *= 10.0 ** (gains_db[i] / 10.0)

                g_stage_lin = 10.0 ** (gains_db[i] / 10.0)
                prev_oip3_mw = 10.0 ** (cum_oip3[i - 1] / 10.0)
                curr_oip3_mw = 10.0 ** (oip3_dbm[i] / 10.0)
                inv_oip3 = 1.0 / (prev_oip3_mw * g_stage_lin) + 1.0 / curr_oip3_mw
                cum_oip3[i] = 10.0 * np.log10(1.0 / inv_oip3)

                prev_p1_mw = 10.0 ** (cum_op1db[i - 1] / 10.0)
                curr_p1_mw = 10.0 ** (op1db_dbm[i] / 10.0)
                inv_p1 = 1.0 / (prev_p1_mw * g_stage_lin) + 1.0 / curr_p1_mw
                cum_op1db[i] = 10.0 * np.log10(1.0 / inv_p1)

            sig_power[i] = pin + cum_gain[i]
            noise_out = 10*np.log10(k_boltz*bw_hz*(t0+290.0*(10**(cum_nf[i]/10)-1))*1000) + cum_gain[i]
            snr_out[i] = sig_power[i] - noise_out

        iip3_total = cum_oip3[-1] - cum_gain[-1]
        mds_dbm = 10*np.log10(k_boltz*bw_hz*(t0+290*(10**(cum_nf[-1]/10)-1))*1000)
        sfdr_db = (2.0 / 3.0) * (iip3_total - mds_dbm)
        compressed = bool(np.any(sig_power > np.asarray(op1db_dbm))) or sig_power[-1] > cum_op1db[-1]

        self.txt_chain_summary.setText(
            f"=== CASCADED SYSTEM SUMMARY ===\n"
            f"Total Chain Gain : {cum_gain[-1]:.2f} dB\n"
            f"Cascaded NF      : {cum_nf[-1]:.2f} dB\n"
            f"Cascaded OIP3    : {cum_oip3[-1]:.2f} dBm (IIP3: {iip3_total:.2f} dBm)\n"
            f"Est. Cascaded OP1dB: {cum_op1db[-1]:.2f} dBm\n"
            f"Output Power     : {sig_power[-1]:.2f} dBm\n"
            f"Output SNR       : {snr_out[-1]:.2f} dB\n"
            f"Spur-Free DR     : {sfdr_db:.2f} dB\n"
            f"Status           : {'WARNING: GAIN COMPRESSION!' if compressed else 'Linear Operation OK'}"
        )

        x = np.arange(1, n + 1)
        self.plt_chain_gain.clear()
        self.plt_chain_gain.plot(x, cum_gain, pen=pg.mkPen('#51cf66', width=2.5), symbol='o', name="Cum. Gain (dB)")
        self.plt_chain_gain.plot(x, cum_nf, pen=pg.mkPen('#ff6b6b', width=2.5), symbol='t', name="Cum. NF (dB)")
        self.plt_chain_gain.plot(x, cum_oip3, pen=pg.mkPen('#339af0', width=2.5), symbol='s', name="Cum. OIP3 (dBm)")

        self.plt_chain_power.clear()
        self.plt_chain_power.plot(x, sig_power, pen=pg.mkPen('#fcc419', width=2.5), symbol='o', name="Signal Pout (dBm)")
        self.plt_chain_power.plot(x, cum_op1db, pen=pg.mkPen('#ff922b', width=2, style=Qt.PenStyle.DashLine), symbol='d', name="Cum. OP1dB (dBm)")
        self.plt_chain_power.plot(x, snr_out, pen=pg.mkPen('#cc5de8', width=2.5), symbol='s', name="Stage SNR (dB)")

    # =========================================================================
    # TAB 3: SUBSTRATES & TRANSMISSION LINES CALCULATOR
    # =========================================================================
    def init_tab_tline(self):
        tab = QWidget()
        layout = QHBoxLayout(tab)
        splitter = QSplitter(Qt.Orientation.Horizontal)
        layout.addWidget(splitter)

        ctrl = QWidget()
        cl = QVBoxLayout(ctrl)

        sub_grp = QGroupBox("Substrate & Geometry Parameters")
        gl = QGridLayout(sub_grp)

        self.cmb_sub_preset = QComboBox()
        self.cmb_sub_preset.addItems([
            "Rogers RO4350B (er=3.48, tand=0.0037)",
            "Rogers RO4003C (er=3.38, tand=0.0027)",
            "RT/duroid 5880 (er=2.20, tand=0.0009)",
            "FR-4 Standard (er=4.40, tand=0.0200)",
            "Alumina 96% (er=9.80, tand=0.0002)",
            "Custom Substrate"
        ])
        self.cmb_sub_preset.currentIndexChanged.connect(self.apply_substrate_preset)

        self.cmb_tl_type = QComboBox()
        self.cmb_tl_type.addItems(["Microstrip", "Symmetric Stripline", "Coplanar Waveguide (CPW)"])
        self.cmb_tl_type.currentIndexChanged.connect(self.update_tline_analysis)

        self.sp_tl_er = self.make_dspin(3.48, 1.0, 100.0, 0.05, "")
        self.sp_tl_tand = self.make_dspin(0.0037, 0.0, 0.5, 0.0005, "", decimals=5)
        self.sp_tl_h = self.make_dspin(0.508, 0.05, 50.0, 0.05, " mm")
        self.sp_tl_t = self.make_dspin(35.0, 1.0, 500.0, 5.0, " μm")
        self.sp_tl_sigma = self.make_dspin(5.8e7, 1e5, 1e9, 1e6, " S/m")
        self.sp_tl_w = self.make_dspin(1.10, 0.02, 50.0, 0.05, " mm")
        self.sp_tl_gap = self.make_dspin(0.25, 0.02, 20.0, 0.05, " mm (CPW Gap)")
        self.sp_tl_len = self.make_dspin(25.0, 0.1, 2000.0, 1.0, " mm")
        self.sp_tl_freq = self.make_dspin(2450.0, 1.0, 100000.0, 50.0, " MHz")

        fields = [
            ("Substrate Preset:", self.cmb_sub_preset),
            ("Line Topology:", self.cmb_tl_type),
            ("Dielectric Const (εr):", self.sp_tl_er),
            ("Loss Tangent (tan δ):", self.sp_tl_tand),
            ("Substrate Height (h):", self.sp_tl_h),
            ("Conductor Thick (t):", self.sp_tl_t),
            ("Conductivity (σ):", self.sp_tl_sigma),
            ("Trace Width (W):", self.sp_tl_w),
            ("CPW Gap (S):", self.sp_tl_gap),
            ("Physical Length (L):", self.sp_tl_len),
            ("Operating Freq:", self.sp_tl_freq),
        ]
        for idx, (lbl, w) in enumerate(fields):
            gl.addWidget(QLabel(lbl), idx, 0)
            gl.addWidget(w, idx, 1)
            if hasattr(w, 'valueChanged'):
                w.valueChanged.connect(self.update_tline_analysis)

        cl.addWidget(sub_grp)

        syn_grp = QGroupBox("Reverse Synthesis (Target Z0 & Phase)")
        sl = QGridLayout(syn_grp)
        self.sp_tl_target_z0 = self.make_dspin(50.0, 5.0, 300.0, 1.0, " Ω")
        self.sp_tl_target_deg = self.make_dspin(90.0, 1.0, 3600.0, 15.0, " deg")
        btn_synth_tl = QPushButton("Synthesize Width (W) & Length (L)")
        btn_synth_tl.clicked.connect(self.synthesize_tline_dimensions)
        sl.addWidget(QLabel("Target Z0:"), 0, 0)
        sl.addWidget(self.sp_tl_target_z0, 0, 1)
        sl.addWidget(QLabel("Target Elec. Len:"), 1, 0)
        sl.addWidget(self.sp_tl_target_deg, 1, 1)
        sl.addWidget(btn_synth_tl, 2, 0, 1, 2)
        cl.addWidget(syn_grp)

        self.txt_tl_readout = QTextEdit()
        self.txt_tl_readout.setReadOnly(True)
        cl.addWidget(self.txt_tl_readout)

        plt_w = QWidget()
        pl = QVBoxLayout(plt_w)
        self.plt_tl_z0 = pg.PlotWidget(title="Characteristic Impedance Z0 (Ω) vs Trace Width W")
        self.plt_tl_z0.setLabel('bottom', 'Trace Width W', units='mm')
        self.plt_tl_z0.setLabel('left', 'Z0 (Ω)')
        self.plt_tl_z0.showGrid(x=True, y=True, alpha=0.3)

        self.plt_tl_loss = pg.PlotWidget(title="Total Insertion Loss (dB) vs Frequency")
        self.plt_tl_loss.setLabel('bottom', 'Frequency', units='MHz')
        self.plt_tl_loss.setLabel('left', 'Attenuation (dB)')
        self.plt_tl_loss.showGrid(x=True, y=True, alpha=0.3)

        pl.addWidget(self.plt_tl_z0)
        pl.addWidget(self.plt_tl_loss)

        splitter.addWidget(ctrl)
        splitter.addWidget(plt_w)
        splitter.setSizes([410, 1070])

        self.tabs.addTab(tab, "3. Substrates & T-Lines")
        self.update_tline_analysis()

    def apply_substrate_preset(self, idx):
        presets = [
            (3.48, 0.0037),
            (3.38, 0.0027),
            (2.20, 0.0009),
            (4.40, 0.0200),
            (9.80, 0.0002),
        ]
        if idx < len(presets):
            er, tand = presets[idx]
            self.sp_tl_er.blockSignals(True)
            self.sp_tl_tand.blockSignals(True)
            self.sp_tl_er.setValue(er)
            self.sp_tl_tand.setValue(tand)
            self.sp_tl_er.blockSignals(False)
            self.sp_tl_tand.blockSignals(False)
            self.update_tline_analysis()

    def compute_tline_metrics(self, w_mm, h_mm, t_um, s_mm, er, tand, sigma, f_mhz, mode):
        c0 = 299792458.0
        t_mm = t_um * 1e-3
        u = max(w_mm / h_mm, 1e-4)

        if mode == "Microstrip":
            u_eff = u + (t_mm / h_mm / np.pi) * np.log(1.0 + 4.0 * np.e / max(t_mm / h_mm, 1e-6))
            e_eff = (er + 1.0) / 2.0 + ((er - 1.0) / 2.0) / np.sqrt(1.0 + 12.0 / u_eff)
            if u_eff <= 1.0:
                z0 = (60.0 / np.sqrt(e_eff)) * np.log(8.0 / u_eff + 0.25 * u_eff)
            else:
                z0 = (120.0 * np.pi / np.sqrt(e_eff)) / (u_eff + 1.393 + 0.667 * np.log(u_eff + 1.444))
        elif mode == "Symmetric Stripline":
            b = 2.0 * h_mm + t_mm
            e_eff = er
            we_b = w_mm / b
            if we_b < 0.35:
                we_b = max(w_mm / b - (0.35 - w_mm / b) ** 2 / (1.0 + 12.0 * t_mm / b), 0.01)
            z0 = (30.0 * np.pi / np.sqrt(er)) / (we_b + 0.441)
        else:
            k0 = w_mm / (w_mm + 2.0 * s_mm)
            kp0 = np.sqrt(max(1.0 - k0 ** 2, 1e-9))
            ratio = special.ellipk(k0 ** 2) / max(special.ellipk(kp0 ** 2), 1e-9)
            a_h=np.pi*w_mm/(4*h_mm);b_h=np.pi*(w_mm+2*s_mm)/(4*h_mm)
            k1=np.exp(a_h-b_h)*(-np.expm1(-2*a_h))/(-np.expm1(-2*b_h))
            m1=np.clip(k1*k1,1e-300,1-1e-14)
            ratio1=special.ellipk(m1)/special.ellipkm1(m1)
            e_eff = 1.0 + 0.5 * (er - 1.0) * ratio1 / ratio
            z0 = (30.0 * np.pi / np.sqrt(e_eff)) / max(ratio, 1e-6)

        f_hz = f_mhz * 1e6
        vp = c0 / np.sqrt(e_eff)
        lambda_g_mm = (vp / f_hz) * 1e3

        mu0 = 4.0 * np.pi * 1e-7
        rs = np.sqrt(np.pi * f_hz * mu0 / sigma)
        alpha_c_db_m = 8.686 * rs / (z0 * (w_mm * 1e-3))
        alpha_d_db_m = 8.686 * (np.pi * f_hz / c0) * (er / np.sqrt(e_eff)) * ((e_eff - 1.0) / (er - 1.0) if abs(er-1)>1e-9 else (1.0 if mode=="Symmetric Stripline" else 0.5)) * tand

        return z0, e_eff, vp, lambda_g_mm, alpha_c_db_m, alpha_d_db_m

    def synthesize_tline_dimensions(self):
        target_z0 = self.sp_tl_target_z0.value()
        target_deg = self.sp_tl_target_deg.value()
        h = self.sp_tl_h.value()
        t = self.sp_tl_t.value()
        s = self.sp_tl_gap.value()
        er = self.sp_tl_er.value()
        tand = self.sp_tl_tand.value()
        sigma = self.sp_tl_sigma.value()
        f = self.sp_tl_freq.value()
        mode = self.cmb_tl_type.currentText()

        w_candidates = np.linspace(0.05, 25.0, 2000)
        z_vals = [self.compute_tline_metrics(w, h, t, s, er, tand, sigma, f, mode)[0] for w in w_candidates]
        best_idx = int(np.argmin(np.abs(np.array(z_vals) - target_z0)))
        best_w = w_candidates[best_idx]

        _, _, _, lambda_g_mm, _, _ = self.compute_tline_metrics(best_w, h, t, s, er, tand, sigma, f, mode)
        best_len = lambda_g_mm * (target_deg / 360.0)

        self.sp_tl_w.setValue(best_w)
        self.sp_tl_len.setValue(best_len)

    def update_tline_analysis(self):
        w = self.sp_tl_w.value()
        h = self.sp_tl_h.value()
        t = self.sp_tl_t.value()
        s = self.sp_tl_gap.value()
        l_mm = self.sp_tl_len.value()
        er = self.sp_tl_er.value()
        tand = self.sp_tl_tand.value()
        sigma = self.sp_tl_sigma.value()
        f = self.sp_tl_freq.value()
        mode = self.cmb_tl_type.currentText()

        z0, e_eff, vp, lambda_g_mm, ac, ad = self.compute_tline_metrics(w, h, t, s, er, tand, sigma, f, mode)
        elec_deg = 360.0 * (l_mm / lambda_g_mm)
        delay_ps = (l_mm * 1e-3 / vp) * 1e12
        total_loss_db = (ac + ad) * (l_mm * 1e-3)

        l_per_m_nh = (z0 / vp) * 1e9
        c_per_m_pf = (1.0 / (z0 * vp)) * 1e12

        self.txt_tl_readout.setText(
            f"=== {mode.upper()} RESULTS ===\n"
            f"Characteristic Z0 : {z0:.2f} Ω\n"
            f"Effective ε_eff   : {e_eff:.4f}\n"
            f"Guide Wavelength  : {lambda_g_mm:.2f} mm\n"
            f"Electrical Length : {elec_deg:.2f}°\n"
            f"Prop. Delay       : {delay_ps:.2f} ps\n"
            f"Conductor Loss    : {ac:.3f} dB/m\n"
            f"Dielectric Loss   : {ad:.3f} dB/m\n"
            f"Line Total Loss   : {total_loss_db:.4f} dB\n"
            f"Inductance L'     : {l_per_m_nh:.2f} nH/m\n"
            f"Capacitance C'    : {c_per_m_pf:.2f} pF/m"
        )

        w_sweep = np.linspace(0.1, max(10.0, w * 2.5), 150)
        z_sweep = [self.compute_tline_metrics(wi, h, t, s, er, tand, sigma, f, mode)[0] for wi in w_sweep]
        self.plt_tl_z0.clear()
        self.plt_tl_z0.plot(w_sweep, z_sweep, pen=pg.mkPen('#339af0', width=2.5))
        self.plt_tl_z0.plot([w], [z0], pen=None, symbol='o', symbolSize=10, symbolBrush='#ff6b6b')

        f_sweep = np.linspace(50.0, max(6000.0, f * 2.0), 150)
        loss_sweep = []
        for fi in f_sweep:
            _, _, _, _, aci, adi = self.compute_tline_metrics(w, h, t, s, er, tand, sigma, fi, mode)
            loss_sweep.append((aci + adi) * (l_mm * 1e-3))
        self.plt_tl_loss.clear()
        self.plt_tl_loss.plot(f_sweep, loss_sweep, pen=pg.mkPen('#fcc419', width=2.5))

    # =========================================================================
    # TAB 4: ANTENNA, TWO-RAY GROUND REFLECTION & KNIFE-EDGE DIFFRACTION
    # =========================================================================
    def init_tab_propagation(self):
        tab = QWidget()
        layout = QHBoxLayout(tab)
        splitter = QSplitter(Qt.Orientation.Horizontal)
        layout.addWidget(splitter)

        ctrl = QWidget()
        cl = QVBoxLayout(ctrl)

        prop_grp = QGroupBox("Antenna, Ground Reflection & Knife-Edge Inputs")
        gl = QGridLayout(prop_grp)

        self.sp_pr_freq = self.make_dspin(915.0, 1.0, 100000.0, 25.0, " MHz")
        self.sp_pr_dist = self.make_dspin(10.0, 0.05, 500.0, 0.5, " km (Total Link)")
        self.sp_pr_ptx = self.make_dspin(30.0, -50.0, 90.0, 1.0, " dBm")
        self.sp_pr_gtx = self.make_dspin(12.0, -20.0, 70.0, 1.0, " dBi")
        self.sp_pr_grx = self.make_dspin(6.0, -20.0, 70.0, 1.0, " dBi")
        self.sp_pr_dish = self.make_dspin(1.2, 0.05, 50.0, 0.1, " m (Dish Dia.)")
        self.sp_pr_htx = self.make_dspin(35.0, 0.5, 2000.0, 1.0, " m (Tx Height)")
        self.sp_pr_hrx = self.make_dspin(10.0, 0.5, 2000.0, 1.0, " m (Rx Height)")
        self.sp_pr_ger = self.make_dspin(15.0, 1.0, 85.0, 1.0, " (Ground εr)")
        self.sp_pr_gsig = self.make_dspin(0.005, 0.00001, 5.0, 0.001, " S/m", decimals=4)
        self.cmb_pr_pol = QComboBox()
        self.cmb_pr_pol.addItems(["Vertical Polarization", "Horizontal Polarization"])
        self.sp_pr_d1 = self.make_dspin(4.0, 0.01, 499.0, 0.2, " km (Obstacle d1)")
        self.sp_pr_hobs = self.make_dspin(32.0, -100.0, 5000.0, 1.0, " m (Obstacle H)")
        self.sp_pr_k = self.make_dspin(1.333, 0.5, 5.0, 0.05, " (Earth K-Factor)", decimals=3)

        p_fields = [
            ("Frequency:", self.sp_pr_freq),
            ("Total Distance (d):", self.sp_pr_dist),
            ("Tx Power:", self.sp_pr_ptx),
            ("Tx Antenna Gain:", self.sp_pr_gtx),
            ("Rx Antenna Gain:", self.sp_pr_grx),
            ("Dish Diameter:", self.sp_pr_dish),
            ("Tx Height (ht):", self.sp_pr_htx),
            ("Rx Height (hr):", self.sp_pr_hrx),
            ("Ground εr:", self.sp_pr_ger),
            ("Ground σ:", self.sp_pr_gsig),
            ("Polarization:", self.cmb_pr_pol),
            ("Obstacle Dist (d1):", self.sp_pr_d1),
            ("Obstacle Height:", self.sp_pr_hobs),
            ("Earth K-Factor:", self.sp_pr_k),
        ]
        for idx, (lbl, w) in enumerate(p_fields):
            gl.addWidget(QLabel(lbl), idx, 0)
            gl.addWidget(w, idx, 1)
            if hasattr(w, 'valueChanged'):
                w.valueChanged.connect(self.update_propagation_analysis)
            elif hasattr(w, 'currentIndexChanged'):
                w.currentIndexChanged.connect(self.update_propagation_analysis)

        cl.addWidget(prop_grp)

        self.txt_prop_readout = QTextEdit()
        self.txt_prop_readout.setReadOnly(True)
        cl.addWidget(self.txt_prop_readout)

        plt_w = QWidget()
        pl = QVBoxLayout(plt_w)
        self.plt_prop_loss = pg.PlotWidget(title="Received Power vs Distance: Free Space (FSPL) vs Two-Ray Ground Reflection")
        self.plt_prop_loss.setLabel('bottom', 'Distance', units='km')
        self.plt_prop_loss.setLabel('left', 'Received Power', units='dBm')
        self.plt_prop_loss.showGrid(x=True, y=True, alpha=0.3)
        self.plt_prop_loss.addLegend()

        self.plt_prop_fresnel = pg.PlotWidget(title="Terrain Profile, Earth Bulge, Knife-Edge Obstacle & 1st Fresnel Zone")
        self.plt_prop_fresnel.setLabel('bottom', 'Distance along Path', units='km')
        self.plt_prop_fresnel.setLabel('left', 'Elevation / Height', units='m')
        self.plt_prop_fresnel.showGrid(x=True, y=True, alpha=0.3)
        self.plt_prop_fresnel.addLegend()

        pl.addWidget(self.plt_prop_loss)
        pl.addWidget(self.plt_prop_fresnel)

        splitter.addWidget(ctrl)
        splitter.addWidget(plt_w)
        splitter.setSizes([410, 1070])

        self.tabs.addTab(tab, "4. Propagation & Knife-Edge")
        self.update_propagation_analysis()

    def update_propagation_analysis(self):
        c0 = 299792458.0
        f_mhz = self.sp_pr_freq.value()
        f_hz = f_mhz * 1e6
        lam = c0 / f_hz
        d_total_km = self.sp_pr_dist.value()
        d_total_m = d_total_km * 1000.0

        ptx = self.sp_pr_ptx.value()
        gtx = self.sp_pr_gtx.value()
        grx = self.sp_pr_grx.value()
        dish_d = self.sp_pr_dish.value()
        ht = self.sp_pr_htx.value()
        hr = self.sp_pr_hrx.value()
        er_g = self.sp_pr_ger.value()
        sig_g = self.sp_pr_gsig.value()
        pol = self.cmb_pr_pol.currentText()
        d1_km = min(self.sp_pr_d1.value(), d_total_km - 0.01)
        d2_km = max(0.01, d_total_km - d1_km)
        h_obs = self.sp_pr_hobs.value()
        k_fac = self.sp_pr_k.value()

        dish_gain_dbi = 10.0 * np.log10(max(0.60 * (np.pi * dish_d / lam) ** 2, 1e-6))
        beamwidth_deg = 70.0 * (lam / dish_d)

        d_m = np.linspace(20.0, d_total_m, 600)
        d_km = d_m / 1000.0

        r_dir = np.sqrt(d_m ** 2 + (ht - hr) ** 2)
        r_ref = np.sqrt(d_m ** 2 + (ht + hr) ** 2)
        sin_psi = (ht + hr) / r_ref
        cos_psi = d_m / r_ref

        e0 = 8.8541878e-12
        er_complex = er_g - 1j * (sig_g / (2.0 * np.pi * f_hz * e0))
        root_term = np.sqrt(er_complex - cos_psi ** 2)

        if "Vertical" in pol:
            gamma_g = (er_complex * sin_psi - root_term) / (er_complex * sin_psi + root_term)
        else:
            gamma_g = (sin_psi - root_term) / (sin_psi + root_term)

        delta_phi = (2.0 * np.pi / lam) * (r_ref - r_dir)
        e_field_factor = np.abs((1.0 / r_dir) + gamma_g * (np.exp(-1j * delta_phi) / r_ref))
        pl_tworay_db = -20.0 * np.log10(np.maximum((lam / (4.0 * np.pi)) * e_field_factor, 1e-18))
        pl_fspl_db = 20.0 * np.log10(4.0 * np.pi * r_dir / lam)

        prx_fspl = ptx + gtx + grx - pl_fspl_db
        prx_tworay = ptx + gtx + grx - pl_tworay_db
        horizon_m=np.sqrt(2*6371000*k_fac*ht)+np.sqrt(2*6371000*k_fac*hr)
        prx_tworay=np.where(d_m<=horizon_m,prx_tworay,np.nan)  # flat-earth two-ray invalid beyond radio horizon

        d1_m = d1_km * 1000.0
        d2_m = d2_km * 1000.0
        r_earth = 6371000.0 * k_fac
        earth_bulge_obs = (d1_m * d2_m) / (2.0 * r_earth)
        los_height_obs = ht + (hr - ht) * (d1_m / d_total_m)
        h_diff = (h_obs + earth_bulge_obs) - los_height_obs
        f1_radius = np.sqrt(lam * d1_m * d2_m / (d1_m + d2_m))
        v_param = h_diff * np.sqrt((2.0 / lam) * ((d1_m + d2_m) / (d1_m * d2_m)))

        s_val, c_val = special.fresnel(v_param)
        f_v = 0.5 * ((0.5 - c_val) - 1j * (0.5 - s_val))
        ke_loss_db = max(0.0, -20.0 * np.log10(max(abs(f_v) * np.sqrt(2.0), 1e-12)))

        total_rx_power = prx_fspl[-1] - ke_loss_db

        self.txt_prop_readout.setText(
            f"=== PROPAGATION & LINK SUMMARY ===\n"
            f"Wavelength (λ)      : {lam*100:.2f} cm\n"
            f"Dish Ref Gain (60%) : {dish_gain_dbi:.2f} dBi (HPBW: {beamwidth_deg:.2f}°)\n"
            f"FSPL @ {d_total_km:.2f} km      : {pl_fspl_db[-1]:.2f} dB\n"
            f"Two-Ray PL @ {d_total_km:.2f} km: {format(pl_tworay_db[-1],'.2f') if d_total_m<=horizon_m else 'N/A (beyond horizon)'} dB\n"
            f"Two-ray radio-horizon bound: {horizon_m/1000:.2f} km; flat terrain/specular reflection only.\n"
            f"1st Fresnel Radius  : {f1_radius:.2f} m (at d1={d1_km:.2f} km)\n"
            f"Earth Bulge at d1   : {earth_bulge_obs:.2f} m\n"
            f"Fresnel v-Parameter : {v_param:.3f}\n"
            f"Knife-Edge Loss     : {ke_loss_db:.2f} dB\n"
            f"Net Rx Power (FS+KE): {total_rx_power:.2f} dBm"
        )

        self.plt_prop_loss.clear()
        self.plt_prop_loss.plot(d_km, prx_fspl, pen=pg.mkPen('#51cf66', width=2), name="Free Space Prx (dBm)")
        self.plt_prop_loss.plot(d_km, prx_tworay, pen=pg.mkPen('#339af0', width=2), name="Two-Ray Ground Reflection Prx (dBm)")

        x_km = np.linspace(0.01, d_total_km - 0.01, 300)
        x_m = x_km * 1000.0
        bulge_curve = (x_m * (d_total_m - x_m)) / (2.0 * r_earth)
        los_curve = ht + (hr - ht) * (x_m / d_total_m)
        f1_env = np.sqrt(lam * x_m * (d_total_m - x_m) / d_total_m)

        self.plt_prop_fresnel.clear()
        self.plt_prop_fresnel.plot(x_km, bulge_curve, pen=pg.mkPen('#868e96', width=2), name="Earth Bulge")
        self.plt_prop_fresnel.plot(x_km, los_curve, pen=pg.mkPen('#51cf66', width=2.5), name="Direct LOS Ray")
        self.plt_prop_fresnel.plot(x_km, los_curve - f1_env, pen=pg.mkPen('#fcc419', width=1.5, style=Qt.PenStyle.DashLine), name="1st Fresnel Lower Bound")
        self.plt_prop_fresnel.plot(x_km, los_curve - 0.6 * f1_env, pen=pg.mkPen('#ff922b', width=1.5, style=Qt.PenStyle.DotLine), name="60% Fresnel Clearance")
        self.plt_prop_fresnel.plot(
            [d1_km, d1_km], [bulge_curve[int(len(x_km) * d1_km / d_total_km)], h_obs + earth_bulge_obs],
            pen=pg.mkPen('#ff6b6b', width=4), name="Knife-Edge Obstacle"
        )

    # =========================================================================
    # TAB 5: DIGITAL MODULATION & SIGNAL IMPAIRMENT ANALYZER
    # =========================================================================
    def init_tab_modulation(self):
        tab = QWidget()
        layout = QHBoxLayout(tab)
        splitter = QSplitter(Qt.Orientation.Horizontal)
        layout.addWidget(splitter)

        ctrl = QWidget()
        cl = QVBoxLayout(ctrl)

        mod_grp = QGroupBox("Modulation & RF Impairment Controls")
        gl = QGridLayout(mod_grp)

        self.cmb_mod_type = QComboBox()
        self.cmb_mod_type.addItems(["BPSK", "QPSK", "8-PSK", "16-QAM", "64-QAM", "256-QAM"])
        self.cmb_mod_type.setCurrentIndex(3)
        self.cmb_mod_type.currentIndexChanged.connect(self.update_modulation_analysis)

        self.sp_mod_syms = self.make_spin(1024, 128, 16384, 256)
        self.sp_mod_srate = self.make_dspin(10.0, 0.1, 1000.0, 1.0, " MSps")
        self.sp_mod_ebn0 = self.make_dspin(18.0, -5.0, 50.0, 0.5, " dB")
        self.sp_mod_pnoise = self.make_dspin(1.5, 0.0, 45.0, 0.5, " deg RMS")
        self.sp_mod_gimb = self.make_dspin(0.3, -10.0, 10.0, 0.1, " dB")
        self.sp_mod_qskew = self.make_dspin(1.5, -30.0, 30.0, 0.5, " deg")
        self.sp_mod_dci = self.make_dspin(0.0, -1.0, 1.0, 0.02, " V")
        self.sp_mod_dcq = self.make_dspin(0.0, -1.0, 1.0, 0.02, " V")

        m_fields = [
            ("Modulation Scheme:", self.cmb_mod_type),
            ("Symbol Count:", self.sp_mod_syms),
            ("Symbol Rate (Rs):", self.sp_mod_srate),
            ("Eb/N0 (dB):", self.sp_mod_ebn0),
            ("Phase Noise:", self.sp_mod_pnoise),
            ("IQ Gain Imbalance:", self.sp_mod_gimb),
            ("IQ Phase Skew:", self.sp_mod_qskew),
            ("I DC Offset:", self.sp_mod_dci),
            ("Q DC Offset:", self.sp_mod_dcq),
        ]
        for idx, (lbl, w) in enumerate(m_fields):
            gl.addWidget(QLabel(lbl), idx, 0)
            gl.addWidget(w, idx, 1)
            if hasattr(w, 'valueChanged'):
                w.valueChanged.connect(self.update_modulation_analysis)

        btn_resim = QPushButton("Regenerate Random Burst")
        btn_resim.clicked.connect(self.update_modulation_analysis)
        gl.addWidget(btn_resim, len(m_fields), 0, 1, 2)
        cl.addWidget(mod_grp)

        self.txt_mod_readout = QTextEdit()
        self.txt_mod_readout.setReadOnly(True)
        cl.addWidget(self.txt_mod_readout)

        plt_w = QWidget()
        pl = QGridLayout(plt_w)

        self.plt_mod_const = pg.PlotWidget(title="IQ Constellation Diagram (Rx vs Ideal)")
        self.plt_mod_const.setAspectLocked(True)
        self.plt_mod_const.setLabel('bottom', 'In-Phase (I)')
        self.plt_mod_const.setLabel('left', 'Quadrature (Q)')
        self.plt_mod_const.showGrid(x=True, y=True, alpha=0.3)

        self.plt_mod_ber = pg.PlotWidget(title="Theoretical BER vs Eb/N0 Curve")
        self.plt_mod_ber.setLabel('bottom', 'Eb/N0', units='dB')
        self.plt_mod_ber.setLabel('left', 'Log10(BER)')
        self.plt_mod_ber.showGrid(x=True, y=True, alpha=0.3)

        self.plt_mod_psd = pg.PlotWidget(title="Baseband Power Spectral Density (Welch PSD)")
        self.plt_mod_psd.setLabel('bottom', 'Frequency Offset', units='MHz')
        self.plt_mod_psd.setLabel('left', 'PSD', units='dB/Hz')
        self.plt_mod_psd.showGrid(x=True, y=True, alpha=0.3)

        self.plt_mod_time = pg.PlotWidget(title="Baseband I & Q Time-Domain Waveforms")
        self.plt_mod_time.setLabel('bottom', 'Sample Index')
        self.plt_mod_time.setLabel('left', 'Amplitude')
        self.plt_mod_time.showGrid(x=True, y=True, alpha=0.3)

        pl.addWidget(self.plt_mod_const, 0, 0)
        pl.addWidget(self.plt_mod_ber, 0, 1)
        pl.addWidget(self.plt_mod_psd, 1, 0)
        pl.addWidget(self.plt_mod_time, 1, 1)

        splitter.addWidget(ctrl)
        splitter.addWidget(plt_w)
        splitter.setSizes([380, 1100])

        self.tabs.addTab(tab, "5. Digital Modulation")
        self.update_modulation_analysis()

    def generate_constellation_alphabet(self, mod_name):
        if mod_name == "BPSK":
            pts = np.array([-1.0, 1.0], dtype=complex)
        elif mod_name == "QPSK":
            pts = np.exp(1j * (np.pi / 4.0 + np.arange(4) * np.pi / 2.0))
        elif mod_name == "8-PSK":
            pts = np.exp(1j * (np.arange(8) * np.pi / 4.0))
        else:
            M = {"16-QAM": 16, "64-QAM": 64, "256-QAM": 256}[mod_name]
            k = int(np.sqrt(M))
            pam = np.arange(-(k - 1), k, 2)
            ii, qq = np.meshgrid(pam, pam)
            pts = (ii + 1j * qq).flatten()
            pts = pts / np.sqrt(np.mean(np.abs(pts) ** 2))
        return pts

    def theoretical_ber(self, mod_name, ebn0_db):
        ebn0_lin = 10.0 ** (ebn0_db / 10.0)
        if mod_name in ("BPSK", "QPSK"):
            return 0.5 * special.erfc(np.sqrt(ebn0_lin))
        elif mod_name == "8-PSK":
            return (1.0 / 3.0) * special.erfc(np.sqrt(3.0 * ebn0_lin) * np.sin(np.pi / 8.0))
        else:
            M = {"16-QAM": 16, "64-QAM": 64, "256-QAM": 256}[mod_name]
            k = np.log2(M)
            arg = np.sqrt((3.0 * k / (M - 1.0)) * ebn0_lin)
            return (2.0 / k) * (1.0 - 1.0 / np.sqrt(M)) * special.erfc(arg / np.sqrt(2.0))

    def update_modulation_analysis(self):
        mod_name = self.cmb_mod_type.currentText()
        n_syms = self.sp_mod_syms.value()
        rs_mhz = self.sp_mod_srate.value()
        ebn0_db = self.sp_mod_ebn0.value()
        pnoise_deg = self.sp_mod_pnoise.value()
        g_imb_db = self.sp_mod_gimb.value()
        q_skew_deg = self.sp_mod_qskew.value()
        dc_i = self.sp_mod_dci.value()
        dc_q = self.sp_mod_dcq.value()

        alphabet = self.generate_constellation_alphabet(mod_name)
        M = len(alphabet)
        bps = int(np.log2(M))

        tx_idx = np.random.randint(0, M, size=n_syms)
        tx_syms = alphabet[tx_idx]

        g_i = 10.0 ** (g_imb_db / 40.0)
        g_q = 10.0 ** (-g_imb_db / 40.0)
        skew_rad = np.deg2rad(q_skew_deg)

        i_imbal = g_i * np.real(tx_syms)
        q_imbal = g_q * (np.imag(tx_syms) * np.cos(skew_rad) + np.real(tx_syms) * np.sin(skew_rad))
        impaired = (i_imbal + 1j * q_imbal) * np.exp(1j * np.deg2rad(np.random.normal(0.0, pnoise_deg, n_syms)))

        esn0_lin = (10.0 ** (ebn0_db / 10.0)) * bps
        noise_std = np.sqrt(1.0 / (2.0 * max(esn0_lin, 1e-6)))
        awgn = noise_std * (np.random.randn(n_syms) + 1j * np.random.randn(n_syms))
        rx_syms = impaired + awgn + (dc_i + 1j * dc_q)

        err_vec = rx_syms - tx_syms
        evm_rms_pct = 100.0 * np.sqrt(np.mean(np.abs(err_vec) ** 2) / np.mean(np.abs(tx_syms) ** 2))
        evm_db = 20.0 * np.log10(max(evm_rms_pct / 100.0, 1e-6))

        dists = np.abs(rx_syms[:, None] - alphabet[None, :])
        dec_idx = np.argmin(dists, axis=1)
        sim_ser = np.mean(dec_idx != tx_idx)
        theo_ber = float(self.theoretical_ber(mod_name, ebn0_db))

        self.txt_mod_readout.setText(
            f"=== {mod_name} DEMODULATION SUMMARY ===\n"
            f"Bits per Symbol  : {bps} bits/sym\n"
            f"Raw Bit Rate     : {rs_mhz * bps:.2f} Mbps\n"
            f"SNR (Es/N0)      : {ebn0_db + 10*np.log10(bps):.2f} dB\n"
            f"EVM (RMS)        : {evm_rms_pct:.2f}% ({evm_db:.2f} dB)\n"
            f"Simulated SER    : {sim_ser:.5f}\n"
            f"Theoretical BER  : {theo_ber:.3e} (Gray AWGN approximation for M-ary)\n"
            f"SER is per symbol, BER per bit; not directly comparable. Phase perturbations are independent symbol jitter. PSD uses illustrative 4-tap shaping, not a standardized TX mask."
        )

        self.plt_mod_const.clear()
        self.plt_mod_const.plot(
            np.real(rx_syms), np.imag(rx_syms),
            pen=None, symbol='o', symbolSize=5, symbolBrush=pg.mkBrush(51, 154, 240, 150)
        )
        self.plt_mod_const.plot(
            np.real(alphabet), np.imag(alphabet),
            pen=None, symbol='+', symbolSize=12, symbolPen=pg.mkPen('#ff6b6b', width=2)
        )

        eb_axis = np.linspace(0.0, 30.0, 150)
        ber_curve = np.maximum(self.theoretical_ber(mod_name, eb_axis), 1e-10)
        self.plt_mod_ber.clear()
        self.plt_mod_ber.plot(eb_axis, np.log10(ber_curve), pen=pg.mkPen('#51cf66', width=2.5))
        self.plt_mod_ber.plot(
            [ebn0_db], [np.log10(max(theo_ber, 1e-10))],
            pen=None, symbol='o', symbolSize=10, symbolBrush='#ff6b6b'
        )

        sps = 4
        up_sig = signal.upfirdn([1.0, 0.8, 0.4, 0.1], rx_syms, up=sps)
        f_psd, pxx = signal.welch(up_sig, fs=rs_mhz * sps, nperseg=256, return_onesided=False)
        idx_sort = np.argsort(f_psd)
        self.plt_mod_psd.clear()
        self.plt_mod_psd.plot(f_psd[idx_sort], 10.0 * np.log10(np.maximum(pxx[idx_sort], 1e-15)), pen=pg.mkPen('#fcc419', width=2))

        self.plt_mod_time.clear()
        n_show = min(200, len(up_sig))
        self.plt_mod_time.plot(np.real(up_sig[:n_show]), pen=pg.mkPen('#339af0', width=2), name="I")
        self.plt_mod_time.plot(np.imag(up_sig[:n_show]), pen=pg.mkPen('#ff6b6b', width=2), name="Q")

    # =========================================================================
    # TAB 6: RF FILTER SYNTHESIS & L-NETWORK IMPEDANCE MATCHING
    # =========================================================================
    def init_tab_filters(self):
        tab = QWidget()
        layout = QHBoxLayout(tab)
        splitter = QSplitter(Qt.Orientation.Horizontal)
        layout.addWidget(splitter)

        ctrl = QWidget()
        cl = QVBoxLayout(ctrl)

        flt_grp = QGroupBox("Analog RF Filter Synthesis Parameters")
        gl = QGridLayout(flt_grp)

        self.cmb_flt_resp = QComboBox()
        self.cmb_flt_resp.addItems(["Butterworth", "Chebyshev Type I", "Chebyshev Type II", "Bessel"])
        self.cmb_flt_band = QComboBox()
        self.cmb_flt_band.addItems(["lowpass", "highpass", "bandpass", "bandstop"])
        self.sp_flt_order = self.make_spin(5, 1, 15, 1)
        self.sp_flt_fc1 = self.make_dspin(1000.0, 1.0, 50000.0, 50.0, " MHz (fc1)")
        self.sp_flt_fc2 = self.make_dspin(1500.0, 2.0, 50000.0, 50.0, " MHz (fc2)")
        self.sp_flt_rip = self.make_dspin(0.5, 0.01, 10.0, 0.1, " dB (Ripple)")
        self.sp_flt_att = self.make_dspin(40.0, 10.0, 120.0, 5.0, " dB (Stop Att.)")

        f_fields = [
            ("Filter Topology:", self.cmb_flt_resp),
            ("Passband Type:", self.cmb_flt_band),
            ("Filter Order (N):", self.sp_flt_order),
            ("Cutoff Freq 1:", self.sp_flt_fc1),
            ("Cutoff Freq 2 (BP/BS):", self.sp_flt_fc2),
            ("Passband Ripple:", self.sp_flt_rip),
            ("Stopband Atten:", self.sp_flt_att),
        ]
        for idx, (lbl, w) in enumerate(f_fields):
            gl.addWidget(QLabel(lbl), idx, 0)
            gl.addWidget(w, idx, 1)
            if hasattr(w, 'valueChanged'):
                w.valueChanged.connect(self.update_filter_analysis)
            elif hasattr(w, 'currentIndexChanged'):
                w.currentIndexChanged.connect(self.update_filter_analysis)

        cl.addWidget(flt_grp)

        match_grp = QGroupBox("L-Network Impedance Matching Calculator")
        ml = QGridLayout(match_grp)
        self.sp_m_rs = self.make_dspin(50.0, 1.0, 5000.0, 5.0, " Ω")
        self.sp_m_rl = self.make_dspin(200.0, 1.0, 5000.0, 5.0, " Ω")
        self.sp_m_xl = self.make_dspin(-35.0, -2000.0, 2000.0, 5.0, " Ω")
        self.sp_m_freq = self.make_dspin(1000.0, 1.0, 50000.0, 50.0, " MHz")

        m_items = [
            ("Source Rs:", self.sp_m_rs),
            ("Load RL:", self.sp_m_rl),
            ("Load Reactance XL:", self.sp_m_xl),
            ("Matching Freq:", self.sp_m_freq),
        ]
        for idx, (lbl, w) in enumerate(m_items):
            ml.addWidget(QLabel(lbl), idx, 0)
            ml.addWidget(w, idx, 1)
            w.valueChanged.connect(self.update_filter_analysis)

        cl.addWidget(match_grp)

        self.txt_flt_readout = QTextEdit()
        self.txt_flt_readout.setReadOnly(True)
        cl.addWidget(self.txt_flt_readout)

        plt_w = QWidget()
        pl = QVBoxLayout(plt_w)
        self.plt_flt_mag = pg.PlotWidget(title="Filter Transmission |S21| & Reflection |S11| (dB)")
        self.plt_flt_mag.setLabel('bottom', 'Frequency', units='MHz')
        self.plt_flt_mag.setLabel('left', 'Response', units='dB')
        self.plt_flt_mag.showGrid(x=True, y=True, alpha=0.3)
        self.plt_flt_mag.addLegend()

        self.plt_flt_gd = pg.PlotWidget(title="Filter Group Delay (ns)")
        self.plt_flt_gd.setLabel('bottom', 'Frequency', units='MHz')
        self.plt_flt_gd.setLabel('left', 'Group Delay (ns)')
        self.plt_flt_gd.showGrid(x=True, y=True, alpha=0.3)

        pl.addWidget(self.plt_flt_mag)
        pl.addWidget(self.plt_flt_gd)

        splitter.addWidget(ctrl)
        splitter.addWidget(plt_w)
        splitter.setSizes([410, 1070])

        self.tabs.addTab(tab, "6. Filters & Matching")
        self.update_filter_analysis()

    def update_filter_analysis(self):
        resp = self.cmb_flt_resp.currentText()
        btype = self.cmb_flt_band.currentText()
        order = self.sp_flt_order.value()
        fc1 = self.sp_flt_fc1.value()
        fc2 = max(fc1 + 10.0, self.sp_flt_fc2.value())
        rip = self.sp_flt_rip.value()
        att = self.sp_flt_att.value()

        wn = 2.0 * np.pi * (fc1 * 1e6 if btype in ("lowpass", "highpass") else np.array([fc1 * 1e6, fc2 * 1e6]))
        if resp == "Butterworth":
            b, a = signal.butter(order, wn, btype=btype, analog=True)
        elif resp == "Chebyshev Type I":
            b, a = signal.cheby1(order, rip, wn, btype=btype, analog=True)
        elif resp == "Chebyshev Type II":
            b, a = signal.cheby2(order, att, wn, btype=btype, analog=True)
        else:
            b, a = signal.bessel(order, wn, btype=btype, analog=True, norm="mag")

        f_max = (fc2 if btype in ("bandpass", "bandstop") else fc1) * 2.5
        f_mhz = np.linspace(max(1.0, f_max * 0.01), f_max, 600)
        w_rad = 2.0 * np.pi * f_mhz * 1e6
        _, h = signal.freqs(b, a, worN=w_rad)

        s21_mag_sq = np.minimum(np.abs(h) ** 2, 1.0)
        s11_mag_sq = 1.0 - s21_mag_sq
        s21_db = 10.0 * np.log10(np.maximum(s21_mag_sq, 1e-12))
        s11_db = 10.0 * np.log10(np.maximum(s11_mag_sq, 1e-12))

        phase_rad = np.unwrap(np.angle(h))
        gd_ns = -np.gradient(phase_rad, w_rad) * 1e9

        self.plt_flt_mag.clear()
        self.plt_flt_mag.plot(f_mhz, s21_db, pen=pg.mkPen('#51cf66', width=2.5), name="|H| transmission magnitude (dB)")
        self.plt_flt_mag.plot(f_mhz, s11_db, pen=pg.mkPen('#ff6b6b', width=2), name="|S11| Return Loss (dB)")

        self.plt_flt_gd.clear()
        self.plt_flt_gd.plot(f_mhz, gd_ns, pen=pg.mkPen('#fcc419', width=2.5), name="Group Delay (ns)")

        rs = self.sp_m_rs.value()
        rl = self.sp_m_rl.value()
        xl = self.sp_m_xl.value()
        fm_hz = self.sp_m_freq.value() * 1e6
        wm = 2.0 * np.pi * fm_hz

        sols=l_match_solutions(rs,rl,xl)
        lines=[f"=== COMPLEX-LOAD L MATCH @ {fm_hz/1e6:.3f} MHz ==="]
        for i,(xs,bs,shunt_load) in enumerate(sols):
            zin=(1j*xs+1/(1/(rl+1j*xl)+1j*bs)) if shunt_load else 1/(1/(rl+1j*(xl+xs))+1j*bs)
            gamma=abs((zin-rs)/(zin+rs))
            se="none" if abs(xs)<1e-10 else (f"L={xs/wm*1e9:.4f} nH" if xs>0 else f"C={-1/(wm*xs)*1e12:.4f} pF")
            sh="none" if abs(bs)<1e-14 else (f"C={bs/wm*1e12:.4f} pF" if bs>0 else f"L={-1/(wm*bs)*1e9:.4f} nH")
            lines += [f"Solution {i+1}: shunt at {'load' if shunt_load else 'source'}",f"  Series {se}; shunt {sh}",f"  X={xs:.5f} ohm; B={bs*1000:.5f} mS; |Gamma|={gamma:.3e}"]
        lines.append("Filter edges: Butterworth/Bessel -3 dB; Cheby I ripple edge; Cheby II stopband edge. S11 inferred for ideal lossless realization.")
        self.txt_flt_readout.setText("\n".join(lines))

    # =========================================================================
    # TAB 7: PHASED ARRAY & ANTENNA RADIATION PATTERN SYNTHESIS
    # =========================================================================
    def init_tab_phased_array(self):
        tab = QWidget()
        layout = QHBoxLayout(tab)
        splitter = QSplitter(Qt.Orientation.Horizontal)
        layout.addWidget(splitter)

        ctrl = QWidget()
        cl = QVBoxLayout(ctrl)

        arr_grp = QGroupBox("Phased Array & Element Parameters")
        gl = QGridLayout(arr_grp)

        self.sp_pa_freq = self.make_dspin(10000.0, 1.0, 300000.0, 100.0, " MHz")
        self.sp_pa_n = self.make_spin(16, 1, 256, 1)
        self.sp_pa_d_lam = self.make_dspin(0.50, 0.05, 5.0, 0.05, " λ", decimals=3)
        self.sp_pa_steer = self.make_dspin(20.0, -90.0, 90.0, 1.0, " deg (θ0)")
        self.sp_pa_man_phase = self.make_dspin(0.0, -360.0, 360.0, 5.0, " deg (Add Δφ)")

        self.cmb_pa_elem = QComboBox()
        self.cmb_pa_elem.addItems([
            "Isotropic Element",
            "Cosine Patch (cos θ, Front Hemisphere)",
            "High-Gain Patch (cos^1.5 θ)",
            "Half-Wave Dipole"
        ])

        self.cmb_pa_win = QComboBox()
        self.cmb_pa_win.addItems([
            "Uniform (Rectangular)",
            "Dolph-Chebyshev",
            "Hamming",
            "Hann",
            "Blackman"
        ])

        self.sp_pa_sll = self.make_dspin(30.0, 10.0, 80.0, 1.0, " dB (Chebyshev SLL)")
        self.sp_pa_floor = self.make_dspin(-45.0, -80.0, -15.0, 5.0, " dB (Plot Floor)")

        pa_fields = [
            ("Operating Frequency:", self.sp_pa_freq),
            ("Element Count (N):", self.sp_pa_n),
            ("Element Spacing (d/λ):", self.sp_pa_d_lam),
            ("Steering Angle (θ0):", self.sp_pa_steer),
            ("Extra Phase Offset (Δφ):", self.sp_pa_man_phase),
            ("Element Pattern:", self.cmb_pa_elem),
            ("Amplitude Tapering:", self.cmb_pa_win),
            ("Chebyshev Sidelobe:", self.sp_pa_sll),
            ("Dynamic Range Floor:", self.sp_pa_floor),
        ]

        for idx, (lbl, w) in enumerate(pa_fields):
            gl.addWidget(QLabel(lbl), idx, 0)
            gl.addWidget(w, idx, 1)
            if hasattr(w, 'valueChanged'):
                w.valueChanged.connect(self.update_phased_array_analysis)
            elif hasattr(w, 'currentIndexChanged'):
                w.currentIndexChanged.connect(self.update_phased_array_analysis)

        cl.addWidget(arr_grp)

        self.txt_pa_readout = QTextEdit()
        self.txt_pa_readout.setReadOnly(True)
        cl.addWidget(self.txt_pa_readout)

        plt_w = QWidget()
        pl = QGridLayout(plt_w)

        self.plt_pa_polar = pg.PlotWidget(title="2D Polar Radiation Pattern (Normalized dB)")
        self.plt_pa_polar.setAspectLocked(True)
        self.plt_pa_polar.setXRange(-1.2, 1.2)
        self.plt_pa_polar.setYRange(-1.2, 1.2)
        self.plt_pa_polar.hideAxis('bottom')
        self.plt_pa_polar.hideAxis('left')
        self.plt_pa_polar.addLegend()

        self.plt_pa_rect = pg.PlotWidget(title="Rectangular Radiation Pattern: Array Factor, Element & Total (dB)")
        self.plt_pa_rect.setLabel('bottom', 'Boresight Angle θ', units='deg')
        self.plt_pa_rect.setLabel('left', 'Normalized Gain', units='dB')
        self.plt_pa_rect.showGrid(x=True, y=True, alpha=0.3)
        self.plt_pa_rect.addLegend()

        self.plt_pa_weights = pg.PlotWidget(title="Element Excitation Distribution (Normalized Amplitude & Progressive Phase)")
        self.plt_pa_weights.setLabel('bottom', 'Element Index (n)')
        self.plt_pa_weights.setLabel('left', 'Amplitude Weight / Wrapped Phase (rad)')
        self.plt_pa_weights.showGrid(x=True, y=True, alpha=0.3)
        self.plt_pa_weights.addLegend()

        pl.addWidget(self.plt_pa_polar, 0, 0)
        pl.addWidget(self.plt_pa_rect, 0, 1)
        pl.addWidget(self.plt_pa_weights, 1, 0, 1, 2)

        splitter.addWidget(ctrl)
        splitter.addWidget(plt_w)
        splitter.setSizes([410, 1070])

        self.tabs.addTab(tab, "7. Phased Array")
        self.update_phased_array_analysis()

    def draw_polar_grid(self, plot_widget, min_db):
        grid_pen = pg.mkPen(color=(90, 105, 125), width=1, style=Qt.PenStyle.DotLine)
        outer_pen = pg.mkPen(color=(160, 175, 195), width=1.5)
        phi = np.linspace(0.0, 2.0 * np.pi, 360)

        plot_widget.plot(np.cos(phi), np.sin(phi), pen=outer_pen)

        span = abs(min_db)
        for db_ring in [-10.0, -20.0, -30.0, -40.0]:
            if db_ring > min_db:
                r_norm = (db_ring - min_db) / span
                plot_widget.plot(r_norm * np.cos(phi), r_norm * np.sin(phi), pen=grid_pen)

        for deg in range(0, 360, 30):
            rad = np.deg2rad(deg)
            x_end = np.sin(rad)
            y_end = np.cos(rad)
            plot_widget.plot([0.0, x_end], [0.0, y_end], pen=grid_pen)

    def update_phased_array_analysis(self):
        c0 = 299792458.0
        f_mhz = self.sp_pa_freq.value()
        lam_m = c0 / (f_mhz * 1e6)
        N = self.sp_pa_n.value()
        d_lam = self.sp_pa_d_lam.value()
        d_m = d_lam * lam_m
        theta0_deg = self.sp_pa_steer.value()
        man_phase_deg = self.sp_pa_man_phase.value()
        elem_type = self.cmb_pa_elem.currentText()
        win_type = self.cmb_pa_win.currentText()
        cheb_sll = self.sp_pa_sll.value()
        min_db = self.sp_pa_floor.value()

        if N == 1 or "Uniform" in win_type:
            weights = np.ones(N)
        elif "Dolph-Chebyshev" in win_type:
            weights = signal.windows.chebwin(N, at=cheb_sll)
        elif "Hamming" in win_type:
            weights = signal.windows.hamming(N)
        elif "Hann" in win_type:
            weights = signal.windows.hann(N)
        else:
            weights = signal.windows.blackman(N)

        weights = weights / np.max(weights)

        theta0_rad = np.deg2rad(theta0_deg)
        beta_steer_rad = -2.0 * np.pi * d_lam * np.sin(theta0_rad) + np.deg2rad(man_phase_deg)
        beta_steer_deg = np.rad2deg(beta_steer_rad)
        elem_indices = np.arange(N)
        elem_phases_rad = elem_indices * beta_steer_rad

        theta_deg = np.linspace(-180.0, 180.0, 1441)
        theta_rad = np.deg2rad(theta_deg)

        psi = 2.0 * np.pi * d_lam * np.sin(theta_rad)[:, None] + elem_phases_rad[None, :]
        af_complex = np.sum(weights[None, :] * np.exp(1j * psi), axis=1)
        af_norm = np.abs(af_complex) / max(np.sum(weights), 1e-12)

        if "Isotropic" in elem_type:
            ep_norm = np.ones_like(theta_rad)
        elif "Cosine Patch" in elem_type:
            ep_norm = np.where(np.abs(theta_deg) <= 90.0, np.cos(theta_rad), 1e-4)
        elif "High-Gain Patch" in elem_type:
            ep_norm = np.where(np.abs(theta_deg) <= 90.0, np.maximum(np.cos(theta_rad), 0.0) ** 1.5, 1e-4)
        else:
            sin_t = np.cos(theta_rad)
            denom = np.where(np.abs(sin_t) < 1e-5, 1e-5, sin_t)
            ep_norm = np.abs(np.cos(0.5 * np.pi * np.sin(theta_rad)) / denom)
            ep_norm = ep_norm / max(np.max(ep_norm), 1e-12)

        total_field = af_norm * ep_norm
        total_norm = total_field / max(np.max(total_field), 1e-12)

        eps = 1e-12
        af_db = np.maximum(20.0 * np.log10(np.maximum(af_norm, eps)), min_db)
        ep_db = np.maximum(20.0 * np.log10(np.maximum(ep_norm, eps)), min_db)
        tot_db = np.maximum(20.0 * np.log10(np.maximum(total_norm, eps)), min_db)

        fwd_mask = (theta_deg >= -90.0) & (theta_deg <= 90.0)
        th_fwd = theta_deg[fwd_mask]
        tot_db_fwd = tot_db[fwd_mask]
        tot_lin_fwd = (total_norm[fwd_mask]) ** 2

        peak_idx = int(np.argmax(tot_db_fwd))
        peak_angle = th_fwd[peak_idx]
        hpbw_deg = contiguous_hpbw(th_fwd,tot_lin_fwd)

        th_rad_fwd = np.deg2rad(th_fwd)
        prad_integral = _trapezoid(tot_lin_fwd * np.cos(th_rad_fwd), th_rad_fwd)
        directivity_lin = 2.0 / max(prad_integral, 1e-9)
        directivity_dbi = 10.0 * np.log10(max(directivity_lin, 1e-6))

        taper_eff = (np.sum(weights) ** 2) / (N * np.sum(weights ** 2))
        grating_limit = 1.0 / (1.0 + abs(np.sin(theta0_rad)))
        has_grating = (d_lam >= grating_limit) and (N > 1)

        self.txt_pa_readout.setText(
            f"=== PHASED ARRAY SYNTHESIS SUMMARY ===\n"
            f"Wavelength (λ)      : {lam_m*1000:.2f} mm\n"
            f"Element Spacing (d) : {d_m*1000:.2f} mm ({d_lam:.3f} λ)\n"
            f"Total Aperture (L)  : {(N-1)*d_m*1000:.2f} mm\n"
            f"Prog. Phase (Δφ)    : {beta_steer_deg:.2f}° / element\n"
            f"Main Beam Peak      : {peak_angle:.2f}°\n"
            f"Half-Power BW (HPBW): {hpbw_deg:.2f}°\n"
            f"Symmetry-est. Directivity: {directivity_dbi:.2f} dBi\n"
            f"Directivity assumes a rotationally symmetric 3D pattern; patch presets are cut-only approximations.\n"
            f"Aperture Taper Eff. : {taper_eff*100:.1f}%\n"
            f"Grating Lobe Limit  : d < {grating_limit:.3f} λ\n"
            f"Grating Status      : {'WARNING: GRATING LOBES PRESENT!' if has_grating else 'Clean (No Grating Lobes)'}"
        )

        self.plt_pa_polar.clear()
        self.draw_polar_grid(self.plt_pa_polar, min_db)
        span = abs(min_db)
        r_tot = (tot_db - min_db) / span
        r_ep = (ep_db - min_db) / span

        x_tot = r_tot * np.sin(theta_rad)
        y_tot = r_tot * np.cos(theta_rad)
        x_ep = r_ep * np.sin(theta_rad)
        y_ep = r_ep * np.cos(theta_rad)

        self.plt_pa_polar.plot(x_ep, y_ep, pen=pg.mkPen('#fcc419', width=1.5, style=Qt.PenStyle.DashLine), name="Element")
        self.plt_pa_polar.plot(x_tot, y_tot, pen=pg.mkPen('#51cf66', width=2.5), name="Total Pattern")

        self.plt_pa_rect.clear()
        self.plt_pa_rect.setYRange(min_db, 2.0)
        self.plt_pa_rect.plot(th_fwd, ep_db[fwd_mask], pen=pg.mkPen('#fcc419', width=1.5, style=Qt.PenStyle.DashLine), name="Element Pattern (dB)")
        self.plt_pa_rect.plot(th_fwd, af_db[fwd_mask], pen=pg.mkPen('#339af0', width=1.8), name="Array Factor (dB)")
        self.plt_pa_rect.plot(th_fwd, tot_db_fwd, pen=pg.mkPen('#51cf66', width=2.5), name="Total Pattern (dB)")
        self.plt_pa_rect.addLine(y=-3.0, pen=pg.mkPen('#ff6b6b', width=1, style=Qt.PenStyle.DotLine))

        self.plt_pa_weights.clear()
        elem_x = np.arange(1, N + 1)
        wrapped_phase = np.angle(np.exp(1j * elem_phases_rad))
        self.plt_pa_weights.plot(elem_x, weights, pen=pg.mkPen('#51cf66', width=2.5), symbol='o', name="Normalized Amplitude Weight")
        self.plt_pa_weights.plot(elem_x, wrapped_phase, pen=pg.mkPen('#ff6b6b', width=2, style=Qt.PenStyle.DashLine), symbol='s', name="Element Phase (rad, [-π, π])")

    # =========================================================================
    # TAB 8: RADAR RANGE EQUATION, RCS & DOPPLER PROCESSING
    # =========================================================================
    def init_tab_radar(self):
        tab = QWidget()
        layout = QHBoxLayout(tab)
        splitter = QSplitter(Qt.Orientation.Horizontal)
        layout.addWidget(splitter)

        ctrl = QWidget()
        cl = QVBoxLayout(ctrl)

        rad_grp = QGroupBox("Radar System & Target Tracking Parameters")
        gl = QGridLayout(rad_grp)

        self.sp_rad_pt_kw = self.make_dspin(50.0, 0.001, 10000.0, 5.0, " kW (Peak Power)")
        self.sp_rad_freq = self.make_dspin(9400.0, 10.0, 150000.0, 100.0, " MHz")
        self.sp_rad_gain = self.make_dspin(34.0, 0.0, 70.0, 1.0, " dBi (Antenna Gain)")

        self.cmb_rad_target = QComboBox()
        self.cmb_rad_target.addItems([
            "Commercial Jetliner (20.0 m²)",
            "Fighter Jet (3.0 m²)",
            "Small Drone / UAV (0.10 m²)",
            "Bird / Insect (0.001 m²)",
            "Maritime Vessel (500.0 m²)",
            "Custom Target RCS"
        ])
        self.cmb_rad_target.currentIndexChanged.connect(self.apply_rcs_preset)

        self.sp_rad_rcs = self.make_dspin(3.0, 0.00001, 10000.0, 0.5, " m² (RCS σ)", decimals=4)
        self.sp_rad_range = self.make_dspin(65.0, 0.1, 1000.0, 5.0, " km (Target R)")
        self.sp_rad_vel = self.make_dspin(280.0, -2000.0, 2000.0, 20.0, " m/s (Radial Velocity)")
        self.sp_rad_tau = self.make_dspin(2.0, 0.01, 1000.0, 0.5, " μs (Pulse Width τ)")
        self.sp_rad_prf = self.make_dspin(2500.0, 10.0, 200000.0, 250.0, " Hz (PRF)")
        self.sp_rad_nf = self.make_dspin(4.5, 0.5, 30.0, 0.5, " dB (Rx NF)")
        self.sp_rad_loss = self.make_dspin(6.0, 0.0, 40.0, 0.5, " dB (System Losses Ls)")
        self.sp_rad_n_int = self.make_spin(32, 1, 1024, 8)
        self.cmb_rad_int_mode = QComboBox()
        self.cmb_rad_int_mode.addItems(["Coherent Integration", "Non-Coherent (Albersheim)"])

        rad_fields = [
            ("Tx Peak Power:", self.sp_rad_pt_kw),
            ("Radar Frequency:", self.sp_rad_freq),
            ("Antenna Gain (G):", self.sp_rad_gain),
            ("Target RCS Preset:", self.cmb_rad_target),
            ("Radar Cross Section:", self.sp_rad_rcs),
            ("Target Distance:", self.sp_rad_range),
            ("Radial Velocity (Vr):", self.sp_rad_vel),
            ("Pulse Width (τ):", self.sp_rad_tau),
            ("Pulse Repetition Freq:", self.sp_rad_prf),
            ("Receiver Noise Figure:", self.sp_rad_nf),
            ("Radar System Losses:", self.sp_rad_loss),
            ("Pulses Integrated (N):", self.sp_rad_n_int),
            ("Integration Mode:", self.cmb_rad_int_mode),
        ]

        for idx, (lbl, w) in enumerate(rad_fields):
            gl.addWidget(QLabel(lbl), idx, 0)
            gl.addWidget(w, idx, 1)
            if hasattr(w, 'valueChanged'):
                w.valueChanged.connect(self.update_radar_analysis)
            elif hasattr(w, 'currentIndexChanged'):
                w.currentIndexChanged.connect(self.update_radar_analysis)

        cl.addWidget(rad_grp)

        self.txt_rad_readout = QTextEdit()
        self.txt_rad_readout.setReadOnly(True)
        cl.addWidget(self.txt_rad_readout)

        plt_w = QWidget()
        pl = QGridLayout(plt_w)

        self.plt_rad_power = pg.PlotWidget(title="Received Radar Echo Power vs Target Distance (1/R⁴)")
        self.plt_rad_power.setLabel('bottom', 'Target Distance', units='km')
        self.plt_rad_power.setLabel('left', 'Echo Power', units='dBm')
        self.plt_rad_power.showGrid(x=True, y=True, alpha=0.3)
        self.plt_rad_power.addLegend()

        self.plt_rad_doppler = pg.PlotWidget(title="Pulse-Doppler Frequency Spectrum & Target Velocity Detection")
        self.plt_rad_doppler.setLabel('bottom', 'Doppler Frequency Offset', units='kHz')
        self.plt_rad_doppler.setLabel('left', 'Relative Power', units='dB')
        self.plt_rad_doppler.showGrid(x=True, y=True, alpha=0.3)
        self.plt_rad_doppler.addLegend()

        self.plt_rad_snr = pg.PlotWidget(title="Single Pulse & Integrated Target SNR vs Distance")
        self.plt_rad_snr.setLabel('bottom', 'Target Distance', units='km')
        self.plt_rad_snr.setLabel('left', 'Signal-to-Noise Ratio', units='dB')
        self.plt_rad_snr.showGrid(x=True, y=True, alpha=0.3)
        self.plt_rad_snr.addLegend()

        pl.addWidget(self.plt_rad_power, 0, 0)
        pl.addWidget(self.plt_rad_doppler, 0, 1)
        pl.addWidget(self.plt_rad_snr, 1, 0, 1, 2)

        splitter.addWidget(ctrl)
        splitter.addWidget(plt_w)
        splitter.setSizes([410, 1070])

        self.tabs.addTab(tab, "8. Radar & Doppler")
        self.update_radar_analysis()

    def apply_rcs_preset(self, idx):
        presets = [20.0, 3.0, 0.10, 0.001, 500.0]
        if idx < len(presets):
            self.sp_rad_rcs.blockSignals(True)
            self.sp_rad_rcs.setValue(presets[idx])
            self.sp_rad_rcs.blockSignals(False)
            self.update_radar_analysis()

    def update_radar_analysis(self):
        c0 = 299792458.0
        pt_w = self.sp_rad_pt_kw.value() * 1000.0
        f_mhz = self.sp_rad_freq.value()
        f_hz = f_mhz * 1e6
        lam = c0 / f_hz
        g_tx_rx = self.sp_rad_gain.value()
        g_lin = 10.0 ** (g_tx_rx / 10.0)
        sigma_rcs = self.sp_rad_rcs.value()
        target_r_km = self.sp_rad_range.value()
        target_r_m = target_r_km * 1000.0
        vr = self.sp_rad_vel.value()
        tau_s = self.sp_rad_tau.value() * 1e-6
        prf_hz = self.sp_rad_prf.value()
        nf_db = self.sp_rad_nf.value()
        ls_db = self.sp_rad_loss.value()
        ls_lin = 10.0 ** (ls_db / 10.0)
        n_int = self.sp_rad_n_int.value()
        int_mode = self.cmb_rad_int_mode.currentText()

        b_rx_hz = 1.0 / max(tau_s, 1e-9)
        k_boltz = 1.380649e-23
        t0 = 290.0
        noise_floor_w = k_boltz * t0 * b_rx_hz * (10.0 ** (nf_db / 10.0))
        noise_floor_dbm = 10.0 * np.log10(noise_floor_w * 1000.0)

        numerator = pt_w * (g_lin ** 2) * (lam ** 2) * sigma_rcs
        denom_const = ((4.0 * np.pi) ** 3) * ls_lin
        pr_target_w = numerator / (denom_const * (target_r_m ** 4))
        pr_target_dbm = 10.0 * np.log10(max(pr_target_w * 1000.0, 1e-25))

        snr_single_lin = pr_target_w / max(noise_floor_w, 1e-25)
        snr_single_db = 10.0 * np.log10(max(snr_single_lin, 1e-12))

        detection_db=albersheim_required_snr(1)
        if int_mode.startswith("Coherent"):
            int_gain_db = 10.0 * np.log10(n_int)
        else:
            int_gain_db = detection_db-albersheim_required_snr(n_int)

        snr_integrated_db = snr_single_db + int_gain_db

        fd_hz = 2.0 * vr / lam
        fd_khz = fd_hz / 1000.0
        fd_alias_khz=((fd_hz+prf_hz/2)%prf_hz-prf_hz/2)/1000

        unambig_range_km = (c0 / (2.0 * prf_hz)) / 1000.0
        unambig_vel_mps = (prf_hz * lam) / 4.0
        range_res_m = (c0 * tau_s) / 2.0

        snr_det_lin = 10.0 ** ((detection_db - int_gain_db) / 10.0)
        rmax_m = (numerator / (denom_const * noise_floor_w * snr_det_lin)) ** 0.25
        rmax_km = rmax_m / 1000.0

        self.txt_rad_readout.setText(
            f"=== RADAR SYSTEM PERFORMANCE ===\n"
            f"Wavelength (λ)      : {lam*1000:.2f} mm ({f_mhz/1000:.2f} GHz)\n"
            f"Range Resolution    : {range_res_m:.2f} m\n"
            f"Unambiguous Range   : {unambig_range_km:.2f} km\n"
            f"Unambiguous Velocity: ±{unambig_vel_mps:.2f} m/s\n"
            f"Doppler true/apparent: {fd_khz:.3f} / {fd_alias_khz:.3f} kHz\n"
            f"Pd=.9, Pfa=1e-6, nonfluctuating target; Doppler spectrum illustrative.\n"
            + ("WARNING: target range exceeds unambiguous range.\n" if target_r_km>unambig_range_km else "")
            + f""
            f"Rx Noise Floor (MDS): {noise_floor_dbm:.2f} dBm\n"
            f"Target Echo Power   : {pr_target_dbm:.2f} dBm\n"
            f"Single-Pulse SNR    : {snr_single_db:.2f} dB\n"
            f"Integrated SNR ({n_int}x): {snr_integrated_db:.2f} dB\n"
            f"Max Detection Range : {rmax_km:.2f} km (@ {detection_db:.2f} dB equivalent SNR)\n"
            f"Detection Status    : {'TARGET DETECTED' if snr_integrated_db >= detection_db else 'BELOW THRESHOLD (UNCONFIRMED)'}"
        )

        r_sweep_km = np.linspace(0.5, max(150.0, target_r_km * 2.2), 300)
        r_sweep_m = r_sweep_km * 1000.0
        pr_sweep_w = numerator / (denom_const * (r_sweep_m ** 4))
        pr_sweep_dbm = 10.0 * np.log10(np.maximum(pr_sweep_w * 1000.0, 1e-25))

        self.plt_rad_power.clear()
        self.plt_rad_power.plot(r_sweep_km, pr_sweep_dbm, pen=pg.mkPen('#339af0', width=2.5), name="Echo Power (dBm)")
        self.plt_rad_power.plot(
            [target_r_km], [pr_target_dbm],
            pen=None, symbol='o', symbolSize=10, symbolBrush='#ff6b6b', name="Current Target"
        )
        self.plt_rad_power.addLine(
            y=noise_floor_dbm, pen=pg.mkPen('#fcc419', width=1.5, style=Qt.PenStyle.DashLine), name="Rx Noise Floor (MDS)"
        )

        doppler_span_khz = prf_hz/2000
        d_freqs = np.linspace(-doppler_span_khz, doppler_span_khz, 500)
        sig_width = max(0.05, 0.02 * doppler_span_khz)
        base_noise = np.random.normal(-45.0, 1.2, len(d_freqs))
        doppler_peak = np.exp(-0.5 * ((d_freqs - fd_alias_khz) / sig_width) ** 2)
        clutter_peak = 0.8 * np.exp(-0.5 * (d_freqs / (sig_width * 0.8)) ** 2)
        d_spectrum = base_noise + 40.0 * doppler_peak + 25.0 * clutter_peak

        self.plt_rad_doppler.clear()
        self.plt_rad_doppler.plot(d_freqs, d_spectrum, pen=pg.mkPen('#51cf66', width=1.8), name="Doppler Spectrum")
        self.plt_rad_doppler.plot([fd_alias_khz], [np.max(d_spectrum)], pen=None, symbol='t', symbolSize=10, symbolBrush='#ff6b6b', name="Target Return")
        self.plt_rad_doppler.addLine(x=0.0, pen=pg.mkPen('#868e96', width=1, style=Qt.PenStyle.DotLine))

        snr_sweep_single = pr_sweep_dbm - noise_floor_dbm
        snr_sweep_int = snr_sweep_single + int_gain_db

        self.plt_rad_snr.clear()
        self.plt_rad_snr.plot(r_sweep_km, snr_sweep_single, pen=pg.mkPen('#868e96', width=1.8, style=Qt.PenStyle.DashLine), name="Single Pulse SNR (dB)")
        self.plt_rad_snr.plot(r_sweep_km, snr_sweep_int, pen=pg.mkPen('#cc5de8', width=2.5), name=f"Integrated SNR ({n_int} Pulses, dB)")
        self.plt_rad_snr.addLine(y=detection_db, pen=pg.mkPen('#ff6b6b', width=1.5, style=Qt.PenStyle.DotLine), name="Detection threshold (Pd=.9, Pfa=1e-6 reference)")
        self.plt_rad_snr.plot([target_r_km], [snr_integrated_db], pen=None, symbol='s', symbolSize=9, symbolBrush='#51cf66')

    # =========================================================================
    # TAB 9: MIXER SPURIOUS & FREQUENCY PLANNING
    # =========================================================================
    def init_tab_mixer_spurs(self):
        tab = QWidget()
        layout = QHBoxLayout(tab)
        splitter = QSplitter(Qt.Orientation.Horizontal)
        layout.addWidget(splitter)

        ctrl = QWidget()
        cl = QVBoxLayout(ctrl)

        mix_grp = QGroupBox("Frequency Plan & Mixer Parameters")
        gl = QGridLayout(mix_grp)

        self.cmb_mx_mode = QComboBox()
        self.cmb_mx_mode.addItems([
            "Downconversion (Low-Side LO: f_LO < f_RF)",
            "Downconversion (High-Side LO: f_LO > f_RF)",
            "Upconversion (Sum: f_IF = f_RF + f_LO)"
        ])

        self.cmb_mx_topo = QComboBox()
        self.cmb_mx_topo.addItems([
            "Double-Balanced (Even m & n Suppressed)",
            "Triple-Balanced (High Isolation & Linearity)",
            "Single-Balanced (Even LO Suppressed)",
            "Unbalanced (No Balance Rejection)"
        ])

        self.sp_mx_frf = self.make_dspin(2450.0, 1.0, 100000.0, 25.0, " MHz (RF Center)")
        self.sp_mx_bwrf = self.make_dspin(100.0, 0.1, 20000.0, 10.0, " MHz (RF BW)")
        self.sp_mx_fif = self.make_dspin(350.0, 0.1, 100000.0, 10.0, " MHz (IF Center)")
        self.sp_mx_bwif = self.make_dspin(40.0, 0.1, 20000.0, 5.0, " MHz (IF BW)")

        self.cb_mx_manual_lo = QCheckBox("Manual LO Override:")
        self.sp_mx_flo = self.make_dspin(2100.0, 0.1, 100000.0, 10.0, " MHz (LO Freq)")
        self.sp_mx_flo.setEnabled(False)

        self.sp_mx_mmax = self.make_spin(6, 1, 10, 1)
        self.sp_mx_nmax = self.make_spin(6, 1, 10, 1)
        self.sp_mx_prf = self.make_dspin(-15.0, -80.0, 20.0, 1.0, " dBm (RF Power)")
        self.sp_mx_plo = self.make_dspin(13.0, -10.0, 30.0, 1.0, " dBm (LO Drive)")
        self.sp_mx_closs = self.make_dspin(6.5, 0.0, 25.0, 0.5, " dB (Conv. Loss)")
        self.sp_mx_loiso = self.make_dspin(40.0, 5.0, 90.0, 2.0, " dB (LO-IF Iso)")
        self.sp_mx_rfiso = self.make_dspin(35.0, 5.0, 90.0, 2.0, " dB (RF-IF Iso)")
        self.sp_mx_iip3 = self.make_dspin(20.0, -10.0, 50.0, 1.0, " dBm (IIP3)")
        self.sp_mx_iip2 = self.make_dspin(55.0, 0.0, 95.0, 1.0, " dBm (IIP2)")
        self.sp_mx_thresh = self.make_dspin(-95.0, -140.0, -20.0, 5.0, " dBc (Min Spur)")

        mx_fields = [
            ("Conversion Mode:", self.cmb_mx_mode),
            ("Mixer Topology:", self.cmb_mx_topo),
            ("RF Center Freq:", self.sp_mx_frf),
            ("RF Passband BW:", self.sp_mx_bwrf),
            ("IF Center Freq:", self.sp_mx_fif),
            ("IF Passband BW:", self.sp_mx_bwif),
            (self.cb_mx_manual_lo, self.sp_mx_flo),
            ("Max RF Order (m):", self.sp_mx_mmax),
            ("Max LO Order (n):", self.sp_mx_nmax),
            ("RF Input Level:", self.sp_mx_prf),
            ("LO Drive Level:", self.sp_mx_plo),
            ("Conversion Loss:", self.sp_mx_closs),
            ("LO-to-IF Isolation:", self.sp_mx_loiso),
            ("RF-to-IF Isolation:", self.sp_mx_rfiso),
            ("Mixer IIP3:", self.sp_mx_iip3),
            ("Mixer IIP2:", self.sp_mx_iip2),
            ("Spur Floor Filter:", self.sp_mx_thresh),
        ]

        for idx, (lbl, w) in enumerate(mx_fields):
            if isinstance(lbl, QWidget):
                gl.addWidget(lbl, idx, 0)
            else:
                gl.addWidget(QLabel(lbl), idx, 0)
            gl.addWidget(w, idx, 1)
            if hasattr(w, 'valueChanged'):
                w.valueChanged.connect(self.update_mixer_spur_analysis)
            elif hasattr(w, 'currentIndexChanged'):
                w.currentIndexChanged.connect(self.update_mixer_spur_analysis)

        self.cb_mx_manual_lo.stateChanged.connect(self.toggle_manual_lo)
        cl.addWidget(mix_grp)

        self.txt_mx_readout = QTextEdit()
        self.txt_mx_readout.setReadOnly(True)
        cl.addWidget(self.txt_mx_readout)

        # Right side: Spur Spectrum + Trajectory Chart + Collision Table
        right_split = QSplitter(Qt.Orientation.Vertical)

        plots_top = QSplitter(Qt.Orientation.Horizontal)
        self.plt_mx_spectrum = pg.PlotWidget(title="Mixer Output Spur Chart (dBc vs Output Frequency)")
        self.plt_mx_spectrum.setLabel('bottom', 'Output Frequency', units='MHz')
        self.plt_mx_spectrum.setLabel('left', 'Relative Level', units='dBc')
        self.plt_mx_spectrum.showGrid(x=True, y=True, alpha=0.3)

        self.plt_mx_traj = pg.PlotWidget(title="Spur Trajectories Across RF Tuning Band (f_out vs f_RF)")
        self.plt_mx_traj.setLabel('bottom', 'RF Input Frequency', units='MHz')
        self.plt_mx_traj.setLabel('left', 'Mixer Output Frequency', units='MHz')
        self.plt_mx_traj.showGrid(x=True, y=True, alpha=0.3)

        plots_top.addWidget(self.plt_mx_spectrum)
        plots_top.addWidget(self.plt_mx_traj)

        tbl_grp = QGroupBox("Mixer Spur Collision Table (Sorted by Severity, Highlighting In-Band IF Collisions)")
        tbl_l = QVBoxLayout(tbl_grp)
        self.tbl_mx_spurs = QTableWidget(0, 7)
        self.tbl_mx_spurs.setHorizontalHeaderLabels([
            "Order (m, n)", "Formula", "Center Freq (MHz)",
            "Spur Band Min (MHz)", "Spur Band Max (MHz)",
            "Est. Level (dBc)", "IF Passband Status"
        ])
        self.tbl_mx_spurs.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.Stretch)
        self.tbl_mx_spurs.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        tbl_l.addWidget(self.tbl_mx_spurs)

        right_split.addWidget(plots_top)
        right_split.addWidget(tbl_grp)
        right_split.setSizes([560, 320])

        splitter.addWidget(ctrl)
        splitter.addWidget(right_split)
        splitter.setSizes([410, 1110])

        self.tabs.addTab(tab, "9. Mixer Spurs & Plan")
        self.update_mixer_spur_analysis()

    def toggle_manual_lo(self):
        self.sp_mx_flo.setEnabled(self.cb_mx_manual_lo.isChecked())
        self.update_mixer_spur_analysis()

    def estimate_spur_level_dbc(self, m, n, sgn, mode_idx, topo, prf, plo, closs, lo_iso, rf_iso, iip3, iip2):
        # Desired fundamental conversion product
        is_desired = False
        if mode_idx in (0, 1) and m == 1 and n == 1 and sgn == -1:
            is_desired = True
        elif mode_idx == 2 and m == 1 and n == 1 and sgn == 1:
            is_desired = True
        if is_desired:
            return 0.0, True

        p_if_desired = prf - closs

        # Direct LO feedthrough (0, n)
        if m == 0:
            harmonic_drop = 0.0 if n == 1 else (12.0 * (n - 1) + (18.0 if ("Double" in topo or "Triple" in topo) and n % 2 == 0 else 0.0))
            p_spur = plo - lo_iso - harmonic_drop
            return p_spur - p_if_desired, False

        # Direct RF feedthrough (m, 0)
        if n == 0:
            harmonic_drop = 0.0 if m == 1 else (15.0 * (m - 1) + (15.0 if ("Double" in topo or "Triple" in topo) and m % 2 == 0 else 0.0))
            p_spur = prf - rf_iso - harmonic_drop
            return p_spur - p_if_desired, False

        # Sum vs Difference fundamental image product (1, 1) with opposite sign
        if m == 1 and n == 1:
            return -1.5, False

        # Specific 2x2 half-IF spur tied directly to IIP2 (IMR = IIP2 - P_RF)
        if m == 2 and n == 2:
            topo_bonus = 6.0 if "Triple" in topo else (0.0 if "Double" in topo else -12.0)
            return -(iip2 - prf) - topo_bonus, False

        # General m*RF +/- n*LO suppression model based on IIP3 backoff & balance symmetry
        backoff = max(5.0, iip3 - prf)
        # RF harmonic order rolloff driven by linearity backoff
        rf_supp = (m - 1) * (0.65 * backoff + 8.0) if m > 1 else 0.0
        # LO harmonic rolloff (square-wave switching mixer has stronger odd LO harmonics)
        lo_supp = 20.0 * math.log10(max(n, 1)) + 4.0 * max(0, n - 1)

        # Balance rejection for even m and/or even n
        bal_bonus = 0.0
        if "Double" in topo:
            if m % 2 == 0:
                bal_bonus += 18.0
            if n % 2 == 0:
                bal_bonus += 18.0
        elif "Triple" in topo:
            if m % 2 == 0:
                bal_bonus += 24.0
            if n % 2 == 0:
                bal_bonus += 24.0
        elif "Single" in topo:
            if n % 2 == 0:
                bal_bonus += 16.0

        level_dbc = -(rf_supp + lo_supp + bal_bonus)
        return level_dbc, False

    def update_mixer_spur_analysis(self):
        mode_idx = self.cmb_mx_mode.currentIndex()
        topo = self.cmb_mx_topo.currentText()
        f_rf = self.sp_mx_frf.value()
        bw_rf = self.sp_mx_bwrf.value()
        f_if = self.sp_mx_fif.value()
        bw_if = self.sp_mx_bwif.value()

        # Reject impossible automatic frequency plans instead of changing the requested target.
        if not self.cb_mx_manual_lo.isChecked() and ((mode_idx==0 and f_rf<=f_if) or (mode_idx==2 and f_if<=f_rf)):
            self.txt_mx_readout.setText("Infeasible automatic plan: low-side downconversion needs RF>IF; sum upconversion needs output (IF label)>input RF.")
            return
        if not self.cb_mx_manual_lo.isChecked():
            if mode_idx == 0:  # Downconversion Low-Side
                f_lo = max(0.1, f_rf - f_if)
            elif mode_idx == 1:  # Downconversion High-Side
                f_lo = f_rf + f_if
            else:  # Upconversion
                f_lo = max(0.1, abs(f_if - f_rf))
            self.sp_mx_flo.blockSignals(True)
            self.sp_mx_flo.setValue(f_lo)
            self.sp_mx_flo.blockSignals(False)
        else:
            f_lo = self.sp_mx_flo.value()

        m_max = self.sp_mx_mmax.value()
        n_max = self.sp_mx_nmax.value()
        prf = self.sp_mx_prf.value()
        plo = self.sp_mx_plo.value()
        closs = self.sp_mx_closs.value()
        lo_iso = self.sp_mx_loiso.value()
        rf_iso = self.sp_mx_rfiso.value()
        iip3 = self.sp_mx_iip3.value()
        iip2 = self.sp_mx_iip2.value()
        thresh_dbc = self.sp_mx_thresh.value()

        rf_min = max(0.01, f_rf - bw_rf / 2.0)
        rf_max = f_rf + bw_rf / 2.0
        if_min = max(0.0, f_if - bw_if / 2.0)
        if_max = f_if + bw_if / 2.0
        adj_margin = max(bw_if, 10.0)

        # Key architecture frequencies
        if mode_idx == 0:
            f_img = abs(f_lo - f_if)
            f_half_if = f_lo + f_if / 2.0
        elif mode_idx == 1:
            f_img = f_lo + f_if
            f_half_if = abs(f_lo - f_if / 2.0)
        else:
            f_img = abs(f_lo - f_rf)
            f_half_if = abs(f_if / 2.0 - f_lo)

        spurs = []
        for m in range(0, m_max + 1):
            for n in range(0, n_max + 1):
                if m == 0 and n == 0:
                    continue
                signs = [1] if (m == 0 or n == 0) else [-1, 1]
                for sgn in signs:
                    f_center = abs(m * f_rf + sgn * n * f_lo)
                    # Evaluate spur band edges across [rf_min, rf_max]
                    v1 = m * rf_min + sgn * n * f_lo
                    v2 = m * rf_max + sgn * n * f_lo
                    if (v1 * v2) < 0.0:
                        f_smin = 0.0
                        f_smax = max(abs(v1), abs(v2))
                    else:
                        f_smin = min(abs(v1), abs(v2))
                        f_smax = max(abs(v1), abs(v2))

                    lvl_dbc, is_desired = self.estimate_spur_level_dbc(
                        m, n, sgn, mode_idx, topo, prf, plo, closs, lo_iso, rf_iso, iip3, iip2
                    )
                    if not is_desired and lvl_dbc < thresh_dbc:
                        continue

                    if is_desired:
                        status = "DESIRED IF"
                    elif f_smax >= if_min and f_smin <= if_max:
                        status = "IN-BAND COLLISION"
                    elif f_smax >= max(0.0, if_min - adj_margin) and f_smin <= (if_max + adj_margin):
                        status = "ADJACENT"
                    else:
                        status = "Out-of-Band"

                    if m == 0:
                        formula = f"{n}*LO"
                    elif n == 0:
                        formula = f"{m}*RF"
                    else:
                        op = "+" if sgn > 0 else "-"
                        formula = f"|{m}*RF {op} {n}*LO|"

                    spurs.append({
                        "m": m, "n": n, "sgn": sgn,
                        "formula": formula,
                        "f_center": f_center,
                        "f_min": f_smin,
                        "f_max": f_smax,
                        "level": lvl_dbc,
                        "status": status,
                        "is_desired": is_desired
                    })

        # Sort: In-Band collisions first (highest level first), then Desired, then Adjacent, then Out-of-Band
        prio = {"IN-BAND COLLISION": 0, "DESIRED IF": 1, "ADJACENT": 2, "Out-of-Band": 3}
        spurs.sort(key=lambda d: (prio[d["status"]], -d["level"]))

        in_band_spurs = [s for s in spurs if s["status"] == "IN-BAND COLLISION"]
        worst_inband = in_band_spurs[0] if in_band_spurs else None

        # Summary Readout
        worst_str = (
            f"{worst_inband['formula']} @ {worst_inband['f_center']:.1f} MHz ({worst_inband['level']:.1f} dBc)"
            if worst_inband else "NONE among enumerated orders above display threshold (NOT guaranteed spur-free)"
        )
        self.txt_mx_readout.setText(
            f"=== FREQUENCY PLAN SUMMARY ===\n"
            f"RF Band          : {rf_min:.2f} – {rf_max:.2f} MHz\n"
            f"LO Frequency     : {f_lo:.2f} MHz\n"
            f"IF Passband      : {if_min:.2f} – {if_max:.2f} MHz\n"
            f"Image Frequency  : {f_img:.2f} MHz\n"
            f"Half-IF Spur RF  : {f_half_if:.2f} MHz\n"
            f"Desired IF Power : {prf - closs:.2f} dBm\n"
            f"In-Band Spurs    : {len(in_band_spurs)} colliding product(s)\n"
            f"Worst In-Band    : {worst_str}\nWARNING: spur LEVELS are uncalibrated heuristics, not guaranteed by IIP2/IIP3. Use a vendor spur table for sign-off."
        )

        # Plot 1: Spur Stem Chart around IF (0 to max(3*f_if, f_rf + f_lo))
        self.plt_mx_spectrum.clear()
        floor_y = thresh_dbc - 10.0

        # Shaded IF Passband Region
        if_region = pg.LinearRegionItem(
            values=[if_min, if_max],
            orientation='vertical',
            brush=pg.mkBrush(81, 207, 102, 40),
            pen=pg.mkPen('#51cf66', width=1, style=Qt.PenStyle.DashLine),
            movable=False
        )
        self.plt_mx_spectrum.addItem(if_region)

        max_plot_freq = max(f_if * 3.5, f_rf * 1.4, f_lo * 1.4, 100.0)
        for sp in spurs:
            fc = sp["f_center"]
            if fc > max_plot_freq:
                continue
            lvl = sp["level"]
            if sp["is_desired"]:
                color, width = '#51cf66', 3.0
            elif sp["status"] == "IN-BAND COLLISION":
                color, width = '#ff6b6b', 2.8
            elif sp["status"] == "ADJACENT":
                color, width = '#fcc419', 1.8
            else:
                color, width = '#339af0', 1.3

            self.plt_mx_spectrum.plot([fc, fc], [floor_y, lvl], pen=pg.mkPen(color, width=width))
            self.plt_mx_spectrum.plot([fc], [lvl], pen=None, symbol='o', symbolSize=6, symbolBrush=color)

        self.plt_mx_spectrum.setYRange(floor_y, 8.0)
        self.plt_mx_spectrum.setXRange(0.0, max_plot_freq)

        # Plot 2: Spur Trajectories vs RF Tuning Range (f_out vs f_RF)
        self.plt_mx_traj.clear()
        if_h_region = pg.LinearRegionItem(
            values=[if_min, if_max],
            orientation='horizontal',
            brush=pg.mkBrush(81, 207, 102, 45),
            pen=pg.mkPen('#51cf66', width=1, style=Qt.PenStyle.DashLine),
            movable=False
        )
        self.plt_mx_traj.addItem(if_h_region)

        rf_sweep = np.linspace(rf_min, rf_max, 120)
        y_view_max = max(if_max * 2.2, f_if + bw_if * 3.0, 50.0)
        for sp in spurs:
            if sp["f_min"] > y_view_max:
                continue
            y_traj = np.abs(sp["m"] * rf_sweep + sp["sgn"] * sp["n"] * f_lo)
            if sp["is_desired"]:
                pen = pg.mkPen('#51cf66', width=3.0)
            elif sp["status"] == "IN-BAND COLLISION":
                pen = pg.mkPen('#ff6b6b', width=2.2)
            elif sp["status"] == "ADJACENT":
                pen = pg.mkPen('#fcc419', width=1.4, style=Qt.PenStyle.DashLine)
            else:
                pen = pg.mkPen('#4c566a', width=1.0)
            self.plt_mx_traj.plot(rf_sweep, y_traj, pen=pen)

        self.plt_mx_traj.setXRange(rf_min, rf_max)
        self.plt_mx_traj.setYRange(max(0.0, if_min - bw_if * 1.5), y_view_max)

        # Populate Collision Table (top 80 most relevant rows)
        display_spurs = spurs[:80]
        self.tbl_mx_spurs.setRowCount(len(display_spurs))
        for r, sp in enumerate(display_spurs):
            row_vals = [
                f"({sp['m']}, {sp['n']})",
                sp["formula"],
                f"{sp['f_center']:.2f}",
                f"{sp['f_min']:.2f}",
                f"{sp['f_max']:.2f}",
                f"{sp['level']:.1f}",
                sp["status"]
            ]
            for c, val in enumerate(row_vals):
                item = QTableWidgetItem(val)
                if sp["status"] == "IN-BAND COLLISION":
                    item.setForeground(QColor('#ff6b6b'))
                elif sp["status"] == "DESIRED IF":
                    item.setForeground(QColor('#51cf66'))
                elif sp["status"] == "ADJACENT":
                    item.setForeground(QColor('#fcc419'))
                self.tbl_mx_spurs.setItem(r, c, item)

    # =========================================================================
    # TAB 10: SMALL-SIGNAL AMPLIFIER STABILITY, GAIN & NOISE CIRCLES (GONZALEZ)
    # =========================================================================
    def init_tab_amp_stability(self):
        tab = QWidget()
        layout = QHBoxLayout(tab)
        splitter = QSplitter(Qt.Orientation.Horizontal)
        layout.addWidget(splitter)

        ctrl = QWidget()
        cl = QVBoxLayout(ctrl)

        # Device Source & Small-Signal FET Model
        dev_grp = QGroupBox("Active Device Source & Small-Signal FET Model")
        dl = QGridLayout(dev_grp)

        self.cmb_amp_src = QComboBox()
        self.cmb_amp_src.addItems([
            "Built-in Parametric GaAs/GaN FET Model",
            "Use Tab 1 Loaded Network (.s2p)"
        ])
        self.cmb_amp_src.currentIndexChanged.connect(self.update_amp_stability_analysis)

        self.sp_amp_gm = self.make_dspin(85.0, 5.0, 1000.0, 5.0, " mS (gm)")
        self.sp_amp_cgs = self.make_dspin(0.45, 0.02, 20.0, 0.05, " pF (Cgs)")
        self.sp_amp_cgd = self.make_dspin(0.06, 0.005, 5.0, 0.01, " pF (Cgd)")
        self.sp_amp_cds = self.make_dspin(0.14, 0.01, 10.0, 0.02, " pF (Cds)")
        self.sp_amp_rds = self.make_dspin(220.0, 10.0, 5000.0, 10.0, " Ω (Rds)")
        self.sp_amp_ri = self.make_dspin(3.5, 0.1, 100.0, 0.5, " Ω (Ri)")
        self.sp_amp_ls = self.make_dspin(0.15, 0.0, 5.0, 0.05, " nH (Source Ls)")

        btn_sync_t1 = QPushButton("Sync Active Network from Tab 1")
        btn_sync_t1.clicked.connect(self.sync_amp_from_tab1)

        dev_fields = [
            ("S-Param Source:", self.cmb_amp_src),
            ("Transconductance:", self.sp_amp_gm),
            ("Gate-Source Cgs:", self.sp_amp_cgs),
            ("Gate-Drain Cgd:", self.sp_amp_cgd),
            ("Drain-Source Cds:", self.sp_amp_cds),
            ("Output Rds:", self.sp_amp_rds),
            ("Input Ri:", self.sp_amp_ri),
            ("Source Induct. Ls:", self.sp_amp_ls),
        ]
        for idx, (lbl, w) in enumerate(dev_fields):
            dl.addWidget(QLabel(lbl), idx, 0)
            dl.addWidget(w, idx, 1)
            if hasattr(w, 'valueChanged'):
                w.valueChanged.connect(self.update_amp_stability_analysis)
        dl.addWidget(btn_sync_t1, len(dev_fields), 0, 1, 2)
        cl.addWidget(dev_grp)

        # Design Frequency, Gain Circle & Noise Circle Parameters
        des_grp = QGroupBox("Design Frequency, Gain & Noise Circle Inputs")
        gl = QGridLayout(des_grp)

        self.sp_amp_fmark = self.make_dspin(2400.0, 10.0, 60000.0, 100.0, " MHz (Design f0)")
        self.cmb_amp_plane = QComboBox()
        self.cmb_amp_plane.addItems([
            "Source Plane (Γs): Stability + Ga + Noise Circles",
            "Load Plane (ΓL): Stability + Gp Circles"
        ])
        self.cmb_amp_plane.currentIndexChanged.connect(self.update_amp_stability_analysis)

        self.sp_amp_gtarget = self.make_dspin(14.0, -5.0, 40.0, 0.5, " dB (Target Gain)")
        self.sp_amp_fmin = self.make_dspin(0.80, 0.05, 15.0, 0.1, " dB (Fmin)")
        self.sp_amp_rn = self.make_dspin(12.0, 0.5, 500.0, 1.0, " Ω (Rn)")
        self.sp_amp_gopt_mag = self.make_dspin(0.55, 0.0, 0.98, 0.05, " (|Γopt|)")
        self.sp_amp_gopt_ang = self.make_dspin(45.0, -180.0, 180.0, 5.0, " deg (∠Γopt)")
        self.sp_amp_nftarget = self.make_dspin(1.40, 0.05, 20.0, 0.1, " dB (Target NF)")

        des_fields = [
            ("Design Frequency:", self.sp_amp_fmark),
            ("Smith Chart Plane:", self.cmb_amp_plane),
            ("Gain Circle (Gp/Ga):", self.sp_amp_gtarget),
            ("Device Fmin:", self.sp_amp_fmin),
            ("Noise Resistance Rn:", self.sp_amp_rn),
            ("|Γopt| Magnitude:", self.sp_amp_gopt_mag),
            ("∠Γopt Phase:", self.sp_amp_gopt_ang),
            ("Noise Circle Target:", self.sp_amp_nftarget),
        ]
        for idx, (lbl, w) in enumerate(des_fields):
            gl.addWidget(QLabel(lbl), idx, 0)
            gl.addWidget(w, idx, 1)
            if hasattr(w, 'valueChanged'):
                w.valueChanged.connect(self.update_amp_stability_analysis)

        cl.addWidget(des_grp)

        self.txt_amp_readout = QTextEdit()
        self.txt_amp_readout.setReadOnly(True)
        cl.addWidget(self.txt_amp_readout)

        # Right side: Smith Chart (Stability/Gain/Noise Circles) + Stability & Gain vs Freq
        plt_w = QWidget()
        pl = QGridLayout(plt_w)

        self.plt_amp_smith = pg.PlotWidget(title="Smith Chart: Stability, Constant Gain & Noise Figure Circles")
        self.plt_amp_smith.setAspectLocked(True)
        self.plt_amp_smith.setXRange(-1.25, 1.25)
        self.plt_amp_smith.setYRange(-1.25, 1.25)
        self.plt_amp_smith.hideAxis('bottom')
        self.plt_amp_smith.hideAxis('left')
        self.plt_amp_smith.addLegend()

        self.plt_amp_stab = pg.PlotWidget(title="Broadband Stability Factors: Rollett K, |Δ| & Edwards-Sinsky μ")
        self.plt_amp_stab.setLabel('bottom', 'Frequency', units='MHz')
        self.plt_amp_stab.setLabel('left', 'Stability Metric')
        self.plt_amp_stab.showGrid(x=True, y=True, alpha=0.3)
        self.plt_amp_stab.addLegend()

        self.plt_amp_gain = pg.PlotWidget(title="Gain Envelope: MAG / MSG & |S21|² vs Frequency")
        self.plt_amp_gain.setLabel('bottom', 'Frequency', units='MHz')
        self.plt_amp_gain.setLabel('left', 'Gain', units='dB')
        self.plt_amp_gain.showGrid(x=True, y=True, alpha=0.3)
        self.plt_amp_gain.addLegend()

        pl.addWidget(self.plt_amp_smith, 0, 0, 2, 1)
        pl.addWidget(self.plt_amp_stab, 0, 1)
        pl.addWidget(self.plt_amp_gain, 1, 1)

        splitter.addWidget(ctrl)
        splitter.addWidget(plt_w)
        splitter.setSizes([410, 1110])

        self.tabs.addTab(tab, "10. Amp Stability & Circles")
        self.update_amp_stability_analysis()

    def sync_amp_from_tab1(self):
        self.cmb_amp_src.setCurrentIndex(1)
        self.update_amp_stability_analysis()

    def compute_fet_s_params(self, freqs_mhz, z0=50.0):
        gm = self.sp_amp_gm.value() * 1e-3
        cgs = self.sp_amp_cgs.value() * 1e-12
        cgd = self.sp_amp_cgd.value() * 1e-12
        cds = self.sp_amp_cds.value() * 1e-12
        rds = self.sp_amp_rds.value()
        ri = self.sp_amp_ri.value()
        ls = self.sp_amp_ls.value() * 1e-9

        n = len(freqs_mhz)
        s_mat = np.zeros((n, 2, 2), dtype=complex)
        I2 = np.eye(2, dtype=complex)

        for i, fm in enumerate(freqs_mhz):
            w = 2.0 * np.pi * fm * 1e6
            # Intrinsic hybrid-pi Y-matrix (common source)
            y_gs = 1.0 / (ri + 1.0 / (1j * w * cgs))
            y_gd = 1j * w * cgd
            y_ds = (1.0 / rds) + 1j * w * cds
            # Intrinsic transconductance with mild transit-time phase lag
            tau = 2.5e-12
            gm_eff = (gm * np.exp(-1j * w * tau)) / (1.0 + 1j * w * cgs * ri)

            Y_int = np.array([
                [y_gs + y_gd, -y_gd],
                [gm_eff - y_gd, y_ds + y_gd]
            ], dtype=complex)

            # Convert to Z-matrix to add series source degeneration inductance Ls
            try:
                Z_tot = np.linalg.inv(Y_int)
            except np.linalg.LinAlgError:
                Z_tot = np.linalg.pinv(Y_int)
            if ls > 0.0:
                z_s = 1j * w * ls
                Z_tot = Z_tot + np.array([[z_s, z_s], [z_s, z_s]], dtype=complex)

            # Z -> S conversion: S = (Z - Z0*I) @ inv(Z + Z0*I)
            s_mat[i] = (Z_tot - z0 * I2) @ np.linalg.inv(Z_tot + z0 * I2)

        return s_mat

    def plot_smith_circle(self, plot_widget, center, radius, pen, name=None, clip_unit=True):
        ang = np.linspace(0.0, 2.0 * np.pi, 360)
        cx, cy = np.real(center), np.imag(center)
        px = cx + radius * np.cos(ang)
        py = cy + radius * np.sin(ang)
        if clip_unit:
            mask = (px ** 2 + py ** 2) <= 1.04
            px = np.where(mask, px, np.nan)
            py = np.where(mask, py, np.nan)
        plot_widget.plot(px, py, pen=pen, name=name)

    def update_amp_stability_analysis(self):
        use_tab1 = (self.cmb_amp_src.currentIndex() == 1) and (self.net_freqs_mhz is not None) and (self.net_s is not None)
        if use_tab1:
            freqs_mhz = self.net_freqs_mhz
            s_mat = self.net_s
            z0 = self.net_z0
            src_label = "Tab 1 Network (.s2p)"
        else:
            freqs_mhz = np.linspace(100.0, 12000.0, 300)
            z0 = 50.0
            s_mat = self.compute_fet_s_params(freqs_mhz, z0=z0)
            src_label = "Built-in GaAs/GaN FET"

        s11 = s_mat[:, 0, 0]
        s12 = s_mat[:, 0, 1]
        s21 = s_mat[:, 1, 0]
        s22 = s_mat[:, 1, 1]
        if np.max(abs(s21))<1e-12:
            for p in (self.plt_amp_smith,self.plt_amp_stab,self.plt_amp_gain):p.clear()
            self.txt_amp_readout.setText("No transmission: select a valid two-port network (not .s1p).")
            return
        if np.any(abs(s12*s21)<1e-12):
            self.txt_amp_readout.setText("Unilateral/degenerate S12*S21: finite K/MAG circle analysis is not applicable. Use unilateral gain design; no fabricated finite K is shown.")
            for p in (self.plt_amp_smith,self.plt_amp_stab,self.plt_amp_gain):p.clear()
            return

        delta = s11 * s22 - s12 * s21
        abs_delta = np.abs(delta)
        s12_s21 = np.abs(s12 * s21)

        # Rollett K-factor & Edwards-Sinsky mu-factor
        K = (1.0 - np.abs(s11) ** 2 - np.abs(s22) ** 2 + abs_delta ** 2) / np.maximum(2.0 * s12_s21, 1e-12)
        mu = (1.0 - np.abs(s11) ** 2) / np.maximum(np.abs(s22 - delta * np.conj(s11)) + s12_s21, 1e-12)

        # MSG (when K <= 1) & MAG (when K > 1 and |Delta| < 1)
        ratio_21_12 = np.abs(s21) / np.maximum(np.abs(s12), 1e-12)
        msg_db = 10.0 * np.log10(np.maximum(ratio_21_12, 1e-12))
        uncond_mask = (K > 1.0) & (abs_delta < 1.0)
        mag_lin = np.where(uncond_mask, ratio_21_12 * (K - np.sqrt(np.maximum(K ** 2 - 1.0, 0.0))), ratio_21_12)
        mag_msg_db = 10.0 * np.log10(np.maximum(mag_lin, 1e-12))
        s21_db = 20.0 * np.log10(np.maximum(np.abs(s21), 1e-12))

        # Plot Broadband Stability
        self.plt_amp_stab.clear()
        self.plt_amp_stab.plot(freqs_mhz, np.clip(K, -2.0, 6.0), pen=pg.mkPen('#51cf66', width=2.5), name="Rollett K (>1 Stable)")
        self.plt_amp_stab.plot(freqs_mhz, np.clip(mu, -1.0, 6.0), pen=pg.mkPen('#339af0', width=2.2), name="Edwards-Sinsky μ (>1 Stable)")
        self.plt_amp_stab.plot(freqs_mhz, abs_delta, pen=pg.mkPen('#fcc419', width=1.8, style=Qt.PenStyle.DashLine), name="|Δ| (<1 Stable)")
        self.plt_amp_stab.addLine(y=1.0, pen=pg.mkPen('#ff6b6b', width=1.2, style=Qt.PenStyle.DotLine))

        # Plot Gain Envelope
        self.plt_amp_gain.clear()
        self.plt_amp_gain.plot(freqs_mhz, mag_msg_db, pen=pg.mkPen('#51cf66', width=2.5), name="MAG / MSG (dB)")
        self.plt_amp_gain.plot(freqs_mhz, s21_db, pen=pg.mkPen('#339af0', width=2.0), name="|S21|² (50Ω Gain, dB)")

        # Evaluate Design Frequency Marker
        f_mark = self.sp_amp_fmark.value()
        idx = int(np.argmin(np.abs(freqs_mhz - f_mark)))
        fm = freqs_mhz[idx]
        self.plt_amp_stab.addLine(x=fm, pen=pg.mkPen('#e5e9f0', width=1, style=Qt.PenStyle.DashLine))
        self.plt_amp_gain.addLine(x=fm, pen=pg.mkPen('#e5e9f0', width=1, style=Qt.PenStyle.DashLine))

        s11_0, s12_0, s21_0, s22_0 = s11[idx], s12[idx], s21[idx], s22[idx]
        del_0 = delta[idx]
        K_0, mu_0, ad_0 = K[idx], mu[idx], abs_delta[idx]
        is_uncond = (K_0 > 1.0) and (ad_0 < 1.0)

        C1 = s11_0 - del_0 * np.conj(s22_0)
        C2 = s22_0 - del_0 * np.conj(s11_0)
        B1 = 1.0 + abs(s11_0) ** 2 - abs(s22_0) ** 2 - ad_0 ** 2
        B2 = 1.0 + abs(s22_0) ** 2 - abs(s11_0) ** 2 - ad_0 ** 2

        # Source & Load Stability Circles
        d_s = abs(s11_0) ** 2 - ad_0 ** 2
        d_l = abs(s22_0) ** 2 - ad_0 ** 2
        cs = np.conj(C1) / (d_s if abs(d_s) > 1e-12 else 1e-12)
        rs = abs(s12_0 * s21_0) / max(abs(d_s), 1e-12)
        cl = np.conj(C2) / (d_l if abs(d_l) > 1e-12 else 1e-12)
        rl = abs(s12_0 * s21_0) / max(abs(d_l), 1e-12)

        # Simultaneous Conjugate Match (if unconditionally stable)
        gms = gml = None
        if is_uncond and abs(C1) > 1e-12 and abs(C2) > 1e-12:
            disc1 = np.sqrt(max(B1 ** 2 - 4.0 * abs(C1) ** 2, 0.0))
            disc2 = np.sqrt(max(B2 ** 2 - 4.0 * abs(C2) ** 2, 0.0))
            gms = (B1 - disc1) / (2.0 * C1) if B1 > 0 else (B1 + disc1) / (2.0 * C1)
            gml = (B2 - disc2) / (2.0 * C2) if B2 > 0 else (B2 + disc2) / (2.0 * C2)

        # Smith Chart Plotting
        self.plt_amp_smith.clear()
        self.draw_smith_grid(self.plt_amp_smith)

        circle_note=""
        plane_is_source = (self.cmb_amp_plane.currentIndex() == 0)
        g_target_db = self.sp_amp_gtarget.value()
        g_target_lin = 10.0 ** (g_target_db / 10.0)
        s21_sq = max(abs(s21_0) ** 2, 1e-12)
        g_norm = g_target_lin / s21_sq

        if plane_is_source:
            # Source Stability Circle
            self.plot_smith_circle(
                self.plt_amp_smith, cs, rs,
                pg.mkPen('#ff6b6b', width=2.2, style=Qt.PenStyle.DashLine),
                name="Source Stability Circle"
            )
            # Constant Available Gain Circle (Ga)
            rad_arg = 1.0 - 2.0 * K_0 * abs(s12_0 * s21_0) * g_norm + (abs(s12_0 * s21_0) ** 2) * (g_norm ** 2)
            if rad_arg<0:circle_note="\nNo real gain-circle locus exists for the selected target."
            if rad_arg >= 0.0:
                denom_a = 1.0 + g_norm * (abs(s11_0) ** 2 - ad_0 ** 2)
                if abs(denom_a) > 1e-12:
                    c_ga = (g_norm * np.conj(C1)) / denom_a
                    r_ga = np.sqrt(rad_arg) / abs(denom_a)
                    self.plot_smith_circle(
                        self.plt_amp_smith, c_ga, r_ga,
                        pg.mkPen('#51cf66', width=2.2),
                        name=f"Ga = {g_target_db:.1f} dB"
                    )

            # Constant Noise Figure Circle
            fmin_lin = 10.0 ** (self.sp_amp_fmin.value() / 10.0)
            f_tgt_lin = 10.0 ** (self.sp_amp_nftarget.value() / 10.0)
            if f_tgt_lin < fmin_lin:
                self.txt_amp_readout.setText("Noise-circle target is below Fmin: impossible for supplied noise parameters.")
                return
            rn = self.sp_amp_rn.value()
            gopt = self.sp_amp_gopt_mag.value() * np.exp(1j * np.deg2rad(self.sp_amp_gopt_ang.value()))
            N_noise = ((f_tgt_lin - fmin_lin) / (4.0 * rn / z0)) * (abs(1.0 + gopt) ** 2)
            c_nf = gopt / (1.0 + N_noise)
            r_nf = np.sqrt(max(N_noise ** 2 + N_noise * (1.0 - abs(gopt) ** 2), 0.0)) / (1.0 + N_noise)
            self.plot_smith_circle(
                self.plt_amp_smith, c_nf, r_nf,
                pg.mkPen('#339af0', width=2.2),
                name=f"NF = {self.sp_amp_nftarget.value():.2f} dB"
            )
            self.plt_amp_smith.plot(
                [np.real(gopt)], [np.imag(gopt)],
                pen=None, symbol='star', symbolSize=13, symbolBrush='#339af0', name="Γopt (Min NF)"
            )
            if gms is not None:
                self.plt_amp_smith.plot(
                    [np.real(gms)], [np.imag(gms)],
                    pen=None, symbol='o', symbolSize=10, symbolBrush='#51cf66', name="Γms (Max Gain)"
                )
        else:
            # Load Stability Circle
            self.plot_smith_circle(
                self.plt_amp_smith, cl, rl,
                pg.mkPen('#ff6b6b', width=2.2, style=Qt.PenStyle.DashLine),
                name="Load Stability Circle"
            )
            # Constant Operating Power Gain Circle (Gp)
            rad_arg = 1.0 - 2.0 * K_0 * abs(s12_0 * s21_0) * g_norm + (abs(s12_0 * s21_0) ** 2) * (g_norm ** 2)
            if rad_arg<0:circle_note="\nNo real gain-circle locus exists for the selected target."
            if rad_arg >= 0.0:
                denom_p = 1.0 + g_norm * (abs(s22_0) ** 2 - ad_0 ** 2)
                if abs(denom_p) > 1e-12:
                    c_gp = (g_norm * np.conj(C2)) / denom_p
                    r_gp = np.sqrt(rad_arg) / abs(denom_p)
                    self.plot_smith_circle(
                        self.plt_amp_smith, c_gp, r_gp,
                        pg.mkPen('#51cf66', width=2.2),
                        name=f"Gp = {g_target_db:.1f} dB"
                    )
            if gml is not None:
                self.plt_amp_smith.plot(
                    [np.real(gml)], [np.imag(gml)],
                    pen=None, symbol='o', symbolSize=10, symbolBrush='#51cf66', name="ΓmL (Max Gain)"
                )

        # Format Readout
        stab_str = "UNCONDITIONALLY STABLE" if is_uncond else "POTENTIALLY UNSTABLE (Check Circles!)"
        src_center_stable = "Stable" if abs(s22_0) < 1.0 else "Unstable"
        load_center_stable = "Stable" if abs(s11_0) < 1.0 else "Unstable"
        if gms is not None and gml is not None:
            zms = z0 * (1.0 + gms) / (1.0 - gms + 1e-12)
            zml = z0 * (1.0 + gml) / (1.0 - gml + 1e-12)
            match_txt = (
                f"Γms (Conj Match) : {abs(gms):.3f} ∠ {np.angle(gms, deg=True):.1f}°  (Zms={zms.real:.1f}{'+' if zms.imag>=0 else '-'}j{abs(zms.imag):.1f} Ω)\n"
                f"ΓmL (Conj Match) : {abs(gml):.3f} ∠ {np.angle(gml, deg=True):.1f}°  (ZmL={zml.real:.1f}{'+' if zml.imag>=0 else '-'}j{abs(zml.imag):.1f} Ω)"
            )
        else:
            match_txt = "Simul. Conj Match: N/A (Device is conditionally stable; use Gain/Stability circles)"

        self.txt_amp_readout.setText(
            f"=== AMPLIFIER ANALYSIS @ {fm:.1f} MHz ({src_label}) ===\n"
            f"Stability Status : {stab_str}\n"
            f"Rollett K / |Δ|  : K = {K_0:.3f},  |Δ| = {ad_0:.3f},  μ = {mu_0:.3f}\n"
            f"{'MAG' if is_uncond else 'MSG'} / |S21|²     : {mag_msg_db[idx]:.2f} dB  /  {s21_db[idx]:.2f} dB\n"
            f"Smith Origin     : Γs=0 is {src_center_stable},  ΓL=0 is {load_center_stable}\n"
            f"{match_txt}{circle_note}"
        )

    # =========================================================================
    # TAB 11: RF POWER AMPLIFIER (CLASS A/AB/B/C) & CRIPPS LOAD-LINE ANALYZER
    # =========================================================================
    def init_tab_power_amp(self):
        tab = QWidget()
        layout = QHBoxLayout(tab)
        splitter = QSplitter(Qt.Orientation.Horizontal)
        layout.addWidget(splitter)

        ctrl = QWidget()
        cl = QVBoxLayout(ctrl)

        pa_grp = QGroupBox("Power Amplifier Bias, Device & Load-Line Inputs")
        gl = QGridLayout(pa_grp)

        self.cmb_pa_class = QComboBox()
        self.cmb_pa_class.addItems([
            "Class AB (α = 240°)",
            "Class A (α = 360°)",
            "Class B (α = 180°)",
            "Class C (α = 120°)",
            "Custom Conduction Angle"
        ])
        self.cmb_pa_class.currentIndexChanged.connect(self.apply_pa_class_preset)

        self.sp_pwr_alpha = self.make_dspin(240.0, 60.0, 360.0, 5.0, " deg (Cond. Angle α)")
        self.sp_pwr_vdd = self.make_dspin(28.0, 2.0, 150.0, 1.0, " V (Supply VDD)")
        self.sp_pwr_vknee = self.make_dspin(3.0, 0.0, 25.0, 0.5, " V (Knee Vknee)")
        self.sp_pwr_imax = self.make_dspin(4.0, 0.05, 100.0, 0.25, " A (Peak Imax)")
        self.sp_pwr_bo = self.make_dspin(0.0, 0.0, 20.0, 0.5, " dB (Drive Backoff)")
        self.sp_pwr_gain = self.make_dspin(14.0, 1.0, 40.0, 0.5, " dB (Stage Gain)")
        self.sp_pwr_rscale = self.make_dspin(1.00, 0.20, 3.00, 0.05, " × Ropt (Load RL)")
        self.sp_pwr_cds = self.make_dspin(2.5, 0.0, 100.0, 0.25, " pF (Output Cds)")
        self.sp_pwr_freq = self.make_dspin(2450.0, 1.0, 50000.0, 50.0, " MHz (Operating f0)")

        pwr_fields = [
            ("PA Class Preset:", self.cmb_pa_class),
            ("Conduction Angle α:", self.sp_pwr_alpha),
            ("Drain Supply VDD:", self.sp_pwr_vdd),
            ("Knee Voltage Vknee:", self.sp_pwr_vknee),
            ("Peak Current Imax:", self.sp_pwr_imax),
            ("Input Drive Backoff:", self.sp_pwr_bo),
            ("Power Gain (G):", self.sp_pwr_gain),
            ("Load Scale (RL/Ropt):", self.sp_pwr_rscale),
            ("Output Cap. Cds:", self.sp_pwr_cds),
            ("Operating Freq f0:", self.sp_pwr_freq),
        ]
        for idx, (lbl, w) in enumerate(pwr_fields):
            gl.addWidget(QLabel(lbl), idx, 0)
            gl.addWidget(w, idx, 1)
            if hasattr(w, 'valueChanged'):
                w.valueChanged.connect(self.update_power_amp_analysis)

        cl.addWidget(pa_grp)

        self.txt_pwr_readout = QTextEdit()
        self.txt_pwr_readout.setReadOnly(True)
        cl.addWidget(self.txt_pwr_readout)

        # Right Plots (2x2 Grid: Load-Line, Time Waveforms, Harmonics, Efficiency vs Backoff)
        plt_w = QWidget()
        pl = QGridLayout(plt_w)

        self.plt_pwr_loadline = pg.PlotWidget(title="Dynamic Load-Line on Transistor I-V Plane (Cripps Model)")
        self.plt_pwr_loadline.setLabel('bottom', 'Drain-Source Voltage Vds', units='V')
        self.plt_pwr_loadline.setLabel('left', 'Drain Current Id', units='A')
        self.plt_pwr_loadline.showGrid(x=True, y=True, alpha=0.3)
        self.plt_pwr_loadline.addLegend()

        self.plt_pwr_wave = pg.PlotWidget(title="Drain Current Id(θ) & Voltage Vds(θ) Waveforms (1 RF Cycle)")
        self.plt_pwr_wave.setLabel('bottom', 'RF Phase Angle θ', units='deg')
        self.plt_pwr_wave.setLabel('left', 'Normalized / Physical Swing')
        self.plt_pwr_wave.showGrid(x=True, y=True, alpha=0.3)
        self.plt_pwr_wave.addLegend()

        self.plt_pwr_harm = pg.PlotWidget(title="Drain Current Fourier Harmonics (IDC, I1, I2, I3, I4)")
        self.plt_pwr_harm.setLabel('bottom', 'Harmonic Order (0=DC, 1=f0, 2=2f0, ...)')
        self.plt_pwr_harm.setLabel('left', 'Current Amplitude', units='A')
        self.plt_pwr_harm.showGrid(x=True, y=True, alpha=0.3)

        self.plt_pwr_eff = pg.PlotWidget(title="Drain Efficiency (η), PAE & Output Power vs Drive Backoff")
        self.plt_pwr_eff.setLabel('bottom', 'Input Drive Backoff', units='dB')
        self.plt_pwr_eff.setLabel('left', 'Efficiency (%) / Pout (dBm)')
        self.plt_pwr_eff.showGrid(x=True, y=True, alpha=0.3)
        self.plt_pwr_eff.addLegend()

        pl.addWidget(self.plt_pwr_loadline, 0, 0)
        pl.addWidget(self.plt_pwr_wave, 0, 1)
        pl.addWidget(self.plt_pwr_harm, 1, 0)
        pl.addWidget(self.plt_pwr_eff, 1, 1)

        splitter.addWidget(ctrl)
        splitter.addWidget(plt_w)
        splitter.setSizes([410, 1110])

        self.tabs.addTab(tab, "11. Power Amp & Load-Line")
        self.update_power_amp_analysis()

    def apply_pa_class_preset(self, idx):
        presets = [240.0, 360.0, 180.0, 120.0]
        if idx < len(presets):
            self.sp_pwr_alpha.blockSignals(True)
            self.sp_pwr_alpha.setValue(presets[idx])
            self.sp_pwr_alpha.blockSignals(False)
            self.update_power_amp_analysis()

    def evaluate_pa_operating_point(self, alpha_deg, vdd, vknee, imax, backoff_db, gain_db, r_load, limit_drive=True):
        alpha_rad = np.deg2rad(alpha_deg)
        half_a = alpha_rad / 2.0
        denom = max(1.0 - np.cos(half_a), 1e-9)
        ipk_full = imax / denom
        iq = -ipk_full * np.cos(half_a)

        k_drive = 10.0 ** (-backoff_db / 20.0)
        theta = np.linspace(-np.pi, np.pi, 1025)
        id_wave = np.maximum(0.0, iq + k_drive * ipk_full * np.cos(theta))

        i_dc = float(_trapezoid(id_wave, theta) / (2.0 * np.pi))
        harmonics = [i_dc]
        for n in range(1, 5):
            i_n = float(_trapezoid(id_wave * np.cos(n * theta), theta) / np.pi)
            harmonics.append(i_n)

        i1 = max(harmonics[1], 0.0)
        if r_load<=0 or vdd<=vknee:raise ValueError("Require RL>0 and VDD>Vknee")
        v_swing_max = vdd-vknee
        clipped = bool(limit_drive and i1*r_load > v_swing_max)
        if clipped:
            def current_at(k):
                return np.maximum(0.,iq+k*ipk_full*np.cos(theta))
            def residual(k):
                iw=current_at(k)
                return float(_trapezoid(iw*np.cos(theta),theta)/np.pi)*r_load-v_swing_max
            k_drive=brentq(residual,0.,k_drive)
            id_wave=current_at(k_drive)
            i_dc=float(_trapezoid(id_wave,theta)/(2*np.pi))
            harmonics=[i_dc]+[float(_trapezoid(id_wave*np.cos(n*theta),theta)/np.pi) for n in range(1,5)]
            i1=max(harmonics[1],0.)
        v1=i1*r_load
        vds_wave=vdd-v1*np.cos(theta)
        p_out_w=0.5*v1*i1

        p_dc_w = vdd * max(i_dc, 1e-12)
        g_lin = 10.0 ** (gain_db / 10.0)
        p_in_w = p_out_w / max(g_lin, 1e-9)
        p_diss_w = max(0.0, p_dc_w + p_in_w - p_out_w)

        eta_pct = 100.0 * (p_out_w / p_dc_w) if i_dc > 1e-9 else 0.0
        pae_pct = 100.0 * ((p_out_w - p_in_w) / p_dc_w) if i_dc > 1e-9 else 0.0

        return {
            "theta": theta,
            "id_wave": id_wave,
            "vds_wave": vds_wave,
            "iq": iq,
            "harmonics": harmonics,
            "v1": v1,
            "clipped": clipped,
            "p_out_w": p_out_w,
            "p_dc_w": p_dc_w,
            "p_in_w": p_in_w,
            "p_diss_w": p_diss_w,
            "eta_pct": eta_pct,
            "pae_pct": pae_pct
        }

    def update_power_amp_analysis(self):
        alpha_deg = self.sp_pwr_alpha.value()
        vdd = self.sp_pwr_vdd.value()
        vknee = min(self.sp_pwr_vknee.value(), vdd - 0.5)
        imax = self.sp_pwr_imax.value()
        bo_db = self.sp_pwr_bo.value()
        gain_db = self.sp_pwr_gain.value()
        r_scale = self.sp_pwr_rscale.value()
        cds_pf = self.sp_pwr_cds.value()
        f0_mhz = self.sp_pwr_freq.value()

        # Compute Cripps optimal load Ropt at 0 dB backoff (full drive)
        full_ref = self.evaluate_pa_operating_point(alpha_deg, vdd, vknee, imax, 0.0, gain_db, 1.0, limit_drive=False)
        i1_full = max(full_ref["harmonics"][1], 1e-6)
        r_opt = (vdd - vknee) / i1_full
        r_load = r_opt * r_scale

        # Evaluate actual operating point
        op = self.evaluate_pa_operating_point(alpha_deg, vdd, vknee, imax, bo_db, gain_db, r_load)
        p_out_dbm = 10.0 * np.log10(max(op["p_out_w"] * 1000.0, 1e-12))

        # Output capacitance Cds impedance & parallel resonant shunt inductance at f0
        w0 = 2.0 * np.pi * f0_mhz * 1e6
        b_cds = w0 * (cds_pf * 1e-12)
        y_opt = (1.0 / max(r_load, 1e-9)) - 1j * b_cds
        z_opt = 1.0 / y_opt
        l_tune_nh = (1.0 / (w0 ** 2 * cds_pf * 1e-12)) * 1e9 if cds_pf > 1e-6 else 0.0

        # Class label
        if alpha_deg >= 359.0:
            cls_name = "Class A"
        elif alpha_deg > 181.0:
            cls_name = "Class AB"
        elif alpha_deg >= 179.0:
            cls_name = "Class B"
        else:
            cls_name = "Class C"

        h = op["harmonics"]
        self.txt_pwr_readout.setText(
            f"=== {cls_name.upper()} PA SUMMARY (α = {alpha_deg:.1f}°) ===\n"
            f"Cripps Ropt / RL : {r_opt:.2f} Ω  /  {r_load:.2f} Ω\n"
            f"RF Output Power  : {op['p_out_w']:.2f} W  ({p_out_dbm:.2f} dBm)\n"
            f"DC Input Power   : {op['p_dc_w']:.2f} W  (IDC = {h[0]:.3f} A)\n"
            f"Dissipated Heat  : {op['p_diss_w']:.2f} W\n"
            f"Drain Eff. (η)   : {op['eta_pct']:.2f}%\n"
            f"PAE (assumed constant G={gain_db:.1f} dB)  : {op['pae_pct']:.2f}%\n"
            f"Harmonics (A)    : I1={h[1]:.3f}, I2={h[2]:.3f}, I3={h[3]:.3f}\n"
            f"Load Z_opt @ f0  : {z_opt.real:.2f} + j{z_opt.imag:.2f} Ω (L_tune={l_tune_nh:.2f} nH)\n"
            f"Status           : {'DRIVE REDUCED to meet voltage limit (approximation, not physical overdrive)' if op['clipped'] else 'Linear Voltage Swing OK'}"
        )

        # Plot 1: Dynamic Load-Line on Transistor I-V Curves
        self.plt_pwr_loadline.clear()
        v_iv = np.linspace(0.0, 2.0 * vdd, 200)
        for frac in [0.2, 0.4, 0.6, 0.8, 1.0]:
            i_curve = (frac * imax) * np.tanh(v_iv / max(vknee * 0.45, 0.25))
            self.plt_pwr_loadline.plot(v_iv, i_curve, pen=pg.mkPen('#4c566a', width=1.0))

        # Knee & Breakdown boundaries
        self.plt_pwr_loadline.addLine(x=vknee, pen=pg.mkPen('#fcc419', width=1.2, style=Qt.PenStyle.DashLine))
        self.plt_pwr_loadline.addLine(x=2.0 * vdd - vknee, pen=pg.mkPen('#ff6b6b', width=1.2, style=Qt.PenStyle.DashLine))

        # Ideal Cripps Ropt reference line
        v_ropt = np.array([vknee, 2.0 * vdd - vknee])
        i_ropt = np.array([imax, 0.0])
        self.plt_pwr_loadline.plot(v_ropt, i_ropt, pen=pg.mkPen('#339af0', width=1.8, style=Qt.PenStyle.DashLine), name="Cripps Ropt Line")

        # Actual Dynamic Load-Line Trajectory
        self.plt_pwr_loadline.plot(op["vds_wave"], op["id_wave"], pen=pg.mkPen('#51cf66', width=2.8), name="Actual Dynamic Load-Line")
        self.plt_pwr_loadline.plot([vdd], [max(op["iq"], 0.0)], pen=None, symbol='o', symbolSize=9, symbolBrush='#ff6b6b', name="Quiescent Bias Q")

        # Plot 2: Time-Domain Drain Current & Voltage Waveforms
        self.plt_pwr_wave.clear()
        th_deg = np.rad2deg(op["theta"])
        self.plt_pwr_wave.plot(th_deg, op["id_wave"], pen=pg.mkPen('#51cf66', width=2.5), name="Drain Current Id (A)")
        self.plt_pwr_wave.plot(th_deg, op["vds_wave"] / max(vdd, 1e-6) * imax, pen=pg.mkPen('#339af0', width=2.0, style=Qt.PenStyle.DashLine), name="Scaled Vds (V/VDD × Imax)")

        # Plot 3: Fourier Harmonic Bar Chart
        self.plt_pwr_harm.clear()
        orders = np.arange(len(h))
        bar = pg.BarGraphItem(x=orders, height=np.abs(h), width=0.55, brush='#fcc419', pen='#e5e9f0')
        self.plt_pwr_harm.addItem(bar)

        # Plot 4: Efficiency (η, PAE) & Pout vs Drive Backoff
        bo_sweep = np.linspace(0.0, 15.0, 61)
        etas, paes, pouts_dbm = [], [], []
        for b in bo_sweep:
            res = self.evaluate_pa_operating_point(alpha_deg, vdd, vknee, imax, b, gain_db, r_load)
            etas.append(res["eta_pct"])
            paes.append(res["pae_pct"])
            pouts_dbm.append(10.0 * np.log10(max(res["p_out_w"] * 1000.0, 1e-12)))

        self.plt_pwr_eff.clear()
        self.plt_pwr_eff.plot(bo_sweep, etas, pen=pg.mkPen('#51cf66', width=2.5), name="Drain Efficiency η (%)")
        self.plt_pwr_eff.plot(bo_sweep, paes, pen=pg.mkPen('#339af0', width=2.2), name="PAE (%)")
        self.plt_pwr_eff.plot(bo_sweep, pouts_dbm, pen=pg.mkPen('#fcc419', width=2.0, style=Qt.PenStyle.DashLine), name="Pout (dBm)")
        self.plt_pwr_eff.addLine(x=bo_db, pen=pg.mkPen('#ff6b6b', width=1.2, style=Qt.PenStyle.DotLine))

    # =========================================================================
    # TAB 12: RF OSCILLATORS, NEGATIVE-RESISTANCE & LEESON PHASE NOISE
    # =========================================================================
    def init_tab_oscillator(self):
        tab = QWidget()
        layout = QHBoxLayout(tab)
        splitter = QSplitter(Qt.Orientation.Horizontal)
        layout.addWidget(splitter)

        ctrl = QWidget()
        cl = QVBoxLayout(ctrl)

        osc_grp = QGroupBox("Oscillator Topology, Tank & Active Cell Inputs")
        gl = QGridLayout(osc_grp)

        self.cmb_osc_topo = QComboBox()
        self.cmb_osc_topo.addItems([
            "Colpitts (Capacitive Tap C1-C2)",
            "Clapp (Series C3 Tank)",
            "Hartley (Inductive Tap L1-L2)"
        ])
        self.cmb_osc_topo.currentIndexChanged.connect(self.update_oscillator_analysis)

        self.sp_osc_f0 = self.make_dspin(1000.0, 1.0, 50000.0, 25.0, " MHz (Target f0)")
        self.sp_osc_l1 = self.make_dspin(10.0, 0.1, 100000.0, 1.0, " nH (L / L1)")
        self.sp_osc_l2 = self.make_dspin(10.0, 0.1, 100000.0, 1.0, " nH (Hartley L2)")
        self.sp_osc_c1 = self.make_dspin(5.066, 0.05, 100000.0, 0.5, " pF (C1)", decimals=3)
        self.sp_osc_c2 = self.make_dspin(5.066, 0.05, 100000.0, 0.5, " pF (C2)", decimals=3)
        self.sp_osc_c3 = self.make_dspin(3.50, 0.05, 100000.0, 0.5, " pF (Clapp C3)", decimals=3)
        self.sp_osc_qu = self.make_dspin(80.0, 5.0, 5000.0, 5.0, " (Unloaded Qu)")
        self.sp_osc_gm = self.make_dspin(45.0, 1.0, 1000.0, 5.0, " mS (Active gm)")
        self.sp_osc_rpar = self.make_dspin(2.5, 0.0, 100.0, 0.5, " Ω (Device Rpar)")
        self.sp_osc_rl = self.make_dspin(200.0, 5.0, 10000.0, 10.0, " Ω (Parallel RL)")

        btn_synth_osc = QPushButton("Auto-Size Tank Components for Target f0")
        btn_synth_osc.clicked.connect(self.synthesize_osc_tank)

        osc_fields = [
            ("Oscillator Topology:", self.cmb_osc_topo),
            ("Target Frequency f0:", self.sp_osc_f0),
            ("Inductance L / L1:", self.sp_osc_l1),
            ("Inductance L2 (Hartley):", self.sp_osc_l2),
            ("Capacitance C1:", self.sp_osc_c1),
            ("Capacitance C2:", self.sp_osc_c2),
            ("Series C3 (Clapp):", self.sp_osc_c3),
            ("Resonator Unloaded Qu:", self.sp_osc_qu),
            ("Transconductance gm:", self.sp_osc_gm),
            ("Device Series Rpar:", self.sp_osc_rpar),
            ("Tank Load Resistance:", self.sp_osc_rl),
        ]
        for idx, (lbl, w) in enumerate(osc_fields):
            gl.addWidget(QLabel(lbl), idx, 0)
            gl.addWidget(w, idx, 1)
            if hasattr(w, 'valueChanged'):
                w.valueChanged.connect(self.update_oscillator_analysis)
        gl.addWidget(btn_synth_osc, len(osc_fields), 0, 1, 2)
        cl.addWidget(osc_grp)

        # Leeson's Phase Noise Model Inputs
        lee_grp = QGroupBox("Leeson's Phase Noise Parameters")
        ll = QGridLayout(lee_grp)
        self.sp_osc_nf = self.make_dspin(4.0, 0.5, 25.0, 0.5, " dB (Device NF)")
        self.sp_osc_psig = self.make_dspin(10.0, -30.0, 35.0, 1.0, " dBm (Active-device input carrier power)")
        self.sp_osc_fc = self.make_dspin(25.0, 0.1, 5000.0, 5.0, " kHz (1/f Corner fc)")

        lee_fields = [
            ("Active Noise Figure F:", self.sp_osc_nf),
            ("Carrier Power Psig:", self.sp_osc_psig),
            ("Flicker Corner fc:", self.sp_osc_fc),
        ]
        for idx, (lbl, w) in enumerate(lee_fields):
            ll.addWidget(QLabel(lbl), idx, 0)
            ll.addWidget(w, idx, 1)
            w.valueChanged.connect(self.update_oscillator_analysis)
        cl.addWidget(lee_grp)

        self.txt_osc_readout = QTextEdit()
        self.txt_osc_readout.setReadOnly(True)
        cl.addWidget(self.txt_osc_readout)

        # Right Plots: Negative Resistance, Reactance Slope, Leeson Phase Noise
        plt_w = QWidget()
        pl = QGridLayout(plt_w)

        self.plt_osc_rin = pg.PlotWidget(title="Negative-Resistance Startup Check: Rin(f) vs Resonator Loss Rres(f)")
        self.plt_osc_rin.setLabel('bottom', 'Frequency', units='MHz')
        self.plt_osc_rin.setLabel('left', 'Resistance', units='Ω')
        self.plt_osc_rin.showGrid(x=True, y=True, alpha=0.3)
        self.plt_osc_rin.addLegend()

        self.plt_osc_x = pg.PlotWidget(title="Resonance & Small-Signal Phase-Slope Screen: Total Loop Reactance Xtot(f)")
        self.plt_osc_x.setLabel('bottom', 'Frequency', units='MHz')
        self.plt_osc_x.setLabel('left', 'Reactance', units='Ω')
        self.plt_osc_x.showGrid(x=True, y=True, alpha=0.3)
        self.plt_osc_x.addLegend()

        self.plt_osc_pn = pg.PlotWidget(title="Leeson's Single-Sideband Phase Noise L(fm) vs Log10 Offset Frequency")
        self.plt_osc_pn.setLabel('bottom', 'Log10(Offset Frequency fm [Hz])  [2=100Hz, 4=10kHz, 6=1MHz]')
        self.plt_osc_pn.setLabel('left', 'SSB Phase Noise', units='dBc/Hz')
        self.plt_osc_pn.showGrid(x=True, y=True, alpha=0.3)
        self.plt_osc_pn.addLegend()

        pl.addWidget(self.plt_osc_rin, 0, 0)
        pl.addWidget(self.plt_osc_x, 0, 1)
        pl.addWidget(self.plt_osc_pn, 1, 0, 1, 2)

        splitter.addWidget(ctrl)
        splitter.addWidget(plt_w)
        splitter.setSizes([410, 1110])

        self.tabs.addTab(tab, "12. RF Oscillators")
        self.update_oscillator_analysis()

    def synthesize_osc_tank(self):
        topo = self.cmb_osc_topo.currentText()
        f0_hz = self.sp_osc_f0.value() * 1e6
        w0 = 2.0 * np.pi * f0_hz
        l1_h = self.sp_osc_l1.value() * 1e-9

        if "Colpitts" in topo:
            c_eq = 1.0 / (w0 ** 2 * l1_h)
            # Symmetric tap C1 = C2 = 2 * C_eq
            c_pf = (2.0 * c_eq) * 1e12
            self.sp_osc_c1.blockSignals(True)
            self.sp_osc_c2.blockSignals(True)
            self.sp_osc_c1.setValue(c_pf)
            self.sp_osc_c2.setValue(c_pf)
            self.sp_osc_c1.blockSignals(False)
            self.sp_osc_c2.blockSignals(False)
        elif "Clapp" in topo:
            c_eq = 1.0 / (w0 ** 2 * l1_h)
            # Make C1 = C2 = 6 * C_eq so series C3 dominates frequency stability
            c12_pf = (6.0 * c_eq) * 1e12
            c3_f = 1.0 / max((1.0 / c_eq) - (2.0 / (6.0 * c_eq)), 1e-18)
            self.sp_osc_c1.blockSignals(True)
            self.sp_osc_c2.blockSignals(True)
            self.sp_osc_c3.blockSignals(True)
            self.sp_osc_c1.setValue(c12_pf)
            self.sp_osc_c2.setValue(c12_pf)
            self.sp_osc_c3.setValue(c3_f * 1e12)
            self.sp_osc_c1.blockSignals(False)
            self.sp_osc_c2.blockSignals(False)
            self.sp_osc_c3.blockSignals(False)
        else:  # Hartley
            l_tot = (self.sp_osc_l1.value() + self.sp_osc_l2.value()) * 1e-9
            c1_pf = (1.0 / (w0 ** 2 * l_tot)) * 1e12
            self.sp_osc_c1.blockSignals(True)
            self.sp_osc_c1.setValue(c1_pf)
            self.sp_osc_c1.blockSignals(False)

        self.update_oscillator_analysis()

    def update_oscillator_analysis(self):
        topo = self.cmb_osc_topo.currentText()
        l1 = self.sp_osc_l1.value() * 1e-9
        l2 = self.sp_osc_l2.value() * 1e-9
        c1 = self.sp_osc_c1.value() * 1e-12
        c2 = self.sp_osc_c2.value() * 1e-12
        c3 = self.sp_osc_c3.value() * 1e-12
        qu = self.sp_osc_qu.value()
        gm = self.sp_osc_gm.value() * 1e-3
        r_par = self.sp_osc_rpar.value()
        r_load = self.sp_osc_rl.value()

        nf_db = self.sp_osc_nf.value()
        psig_dbm = self.sp_osc_psig.value()
        fc_hz = self.sp_osc_fc.value() * 1e3

        # Compute natural resonant frequency f_osc and effective tank L/C
        if "Colpitts" in topo:
            c_eff = (c1 * c2) / (c1 + c2)
            l_eff = l1
            tap_ratio = c2 / max(c1, 1e-18)
        elif "Clapp" in topo:
            c_eff = 1.0 / ((1.0 / c1) + (1.0 / c2) + (1.0 / c3))
            l_eff = l1
            tap_ratio = c2 / max(c1, 1e-18)
        else:  # Hartley
            l_eff = l1 + l2
            c_eff = c1
            tap_ratio = l1 / max(l2, 1e-18)

        w_osc = 1.0 / np.sqrt(max(l_eff * c_eff, 1e-30))
        f_osc_hz = w_osc / (2.0 * np.pi)
        f_osc_mhz = f_osc_hz / 1e6

        f_lc_hz=f_osc_hz
        r_su=w_osc*l_eff/qu
        def impedances(f_hz):
            w=2*np.pi*np.asarray(f_hz)
            if "Hartley" in topo:
                z1=1j*w*l1;z2=1j*w*l2
                zcap=1/(1j*w*c1)
                zr=r_su+zcap*r_load/(zcap+r_load)
            else:
                z1=1/(1j*w*c1);z2=1/(1j*w*c2)
                branch=r_su+1j*w*l1
                if "Clapp" in topo:branch=branch+1/(1j*w*c3)
                zr=branch*r_load/(branch+r_load)
            za=r_par+z1+z2+gm*z1*z2
            return za,zr
        grid=np.geomspace(f_lc_hz*.1,f_lc_hz*10,1600)
        xx=np.imag(sum(impedances(grid)))
        roots=[]
        for i in np.where(xx[:-1]*xx[1:]<0)[0]:
            fr=brentq(lambda f:float(np.imag(sum(impedances(f)))),grid[i],grid[i+1])
            # Reject a reactance pole masquerading as a zero.
            if abs(np.imag(sum(impedances(fr))))<1e-5:roots.append(fr)
        if not roots:
            for p in (self.plt_osc_rin,self.plt_osc_x,self.plt_osc_pn):p.clear()
            self.txt_osc_readout.setText("No reactance-zero candidate in 0.1..10 times LC frequency. No startup or Leeson prediction reported.")
            return
        roots.sort(key=lambda f:(float(np.real(sum(impedances(f))))>=0,abs(np.log(f/f_lc_hz))))
        f_osc_hz=roots[0];f_osc_mhz=f_osc_hz/1e6;w_osc=2*np.pi*f_osc_hz
        za0,zr0=impedances(f_osc_hz)
        rin_0=float(za0.real);rres_0=float(zr0.real);rnet_0=rin_0+rres_0
        startup_ratio=-rin_0/rres_0 if rin_0<0 and rres_0>0 else 0.
        df=f_osc_hz*1e-5
        dx_df=float(np.imag(sum(impedances(f_osc_hz+df))-sum(impedances(f_osc_hz-df)))/(2*df)*1e6)
        # Equivalent passive resonance-slope Q; not an amplitude-stability certificate.
        ql=abs(f_osc_hz*dx_df/1e6/(2*max(rres_0,1e-12)))
        gamma_in_0=(za0-50)/(za0+50)
        f_sweep_mhz=np.linspace(f_osc_mhz*.4,f_osc_mhz*1.8,600)
        za,zr=impedances(f_sweep_mhz*1e6)
        z_in=za;z_res=zr;z_tot=za+zr
        r_in=za.real;r_res=zr.real;x_tot=z_tot.imag
        idx0=int(np.argmin(abs(f_sweep_mhz-f_osc_mhz)))
        if rnet_0<0 and dx_df>0:
            status_str="STARTUP CANDIDATE (small-signal only; steady amplitude not solved)"
        else:
            status_str="NO VALID STARTUP under the selected series negative-resistance screen"

        # Leeson's Single-Sideband Phase Noise Model
        fm_log = np.linspace(2.0, 7.0, 300)  # 100 Hz to 10 MHz
        fm_hz = 10.0 ** fm_log
        kT = 1.380649e-23 * 290.0
        F_lin = 10.0 ** (nf_db / 10.0)
        p_sig_w = 10.0 ** ((psig_dbm - 30.0) / 10.0)
        f_half_bw = f_osc_hz / max(2.0 * ql, 1e-6)

        l_lin = (F_lin * kT / (2.0 * max(p_sig_w, 1e-15))) * (1.0 + (f_half_bw / fm_hz) ** 2) * (1.0 + fc_hz / fm_hz)
        l_dbc = 10.0 * np.log10(np.maximum(l_lin, 1e-25))

        def pn_at(offset_hz):
            val = (F_lin * kT / (2.0 * max(p_sig_w, 1e-15))) * (1.0 + (f_half_bw / offset_hz) ** 2) * (1.0 + fc_hz / offset_hz)
            return 10.0 * np.log10(max(val, 1e-25))

        self.txt_osc_readout.setText(
            f"=== {topo.split('(')[0].strip().upper()} OSCILLATOR SUMMARY ===\n"
            f"Loaded Candidate : {f_osc_mhz:.3f} MHz (ideal LC={f_lc_hz/1e6:.3f} MHz; tap={tap_ratio:.2f})\n"
            f"Effective L / C  : {l_eff*1e9:.2f} nH  /  {c_eff*1e12:.3f} pF\n"
            f"Slope-equiv QL   : {ql:.2f}  (Half-BW f0/2QL = {f_half_bw/1e6:.3f} MHz)\n"
            f"Active Rin @ f0  : {rin_0:.2f} Ω  (|Γin| = {abs(gamma_in_0):.2f})\n"
            f"Tank Loss Rres   : {rres_0:.2f} Ω  (Net Loop R = {rnet_0:.2f} Ω)\n"
            f"Startup Margin   : |Rin|/Rres = {startup_ratio:.2f}x  (dX/df={dx_df:+.2f} Ω/MHz)\n"
            f"Startup Screen   : {status_str}\n"
            f"Leeson PN @ 10k  : {pn_at(1e4):.2f} dBc/Hz\n"
            f"Leeson PN @ 100k : {pn_at(1e5):.2f} dBc/Hz\n"
            f"Leeson PN @ 1M   : {pn_at(1e6):.2f} dBc/Hz\n"
            f"Convention: FkT/(2P), P at active input, T=290K; Q is passive slope equivalent. Hartley assumes M=0.\n3x resistance margin is heuristic, not full Kurokawa stability."
        )

        # Plot 1: Negative Resistance Rin(f) vs Resonator Loss
        self.plt_osc_rin.clear()
        self.plt_osc_rin.plot(f_sweep_mhz, r_in, pen=pg.mkPen('#ff6b6b', width=2.5), name="Active Rin(f) (Ω)")
        self.plt_osc_rin.plot(f_sweep_mhz, -r_res, pen=pg.mkPen('#51cf66', width=2.0, style=Qt.PenStyle.DashLine), name="-Rres(f) Startup Limit")
        self.plt_osc_rin.plot(f_sweep_mhz, -3.0 * r_res, pen=pg.mkPen('#fcc419', width=1.6, style=Qt.PenStyle.DotLine), name="-3×Rres(f) heuristic margin")
        self.plt_osc_rin.addLine(y=0.0, pen=pg.mkPen('#868e96', width=1))
        self.plt_osc_rin.addLine(x=f_osc_mhz, pen=pg.mkPen('#e5e9f0', width=1, style=Qt.PenStyle.DashLine))
        self.plt_osc_rin.plot([f_osc_mhz], [rin_0], pen=None, symbol='o', symbolSize=9, symbolBrush='#ff6b6b')

        # Plot 2: Total Loop Reactance Xtot(f)
        self.plt_osc_x.clear()
        self.plt_osc_x.plot(f_sweep_mhz, x_tot, pen=pg.mkPen('#339af0', width=2.5), name="Total Reactance Xtot(f)")
        self.plt_osc_x.addLine(y=0.0, pen=pg.mkPen('#51cf66', width=1.2, style=Qt.PenStyle.DashLine))
        self.plt_osc_x.addLine(x=f_osc_mhz, pen=pg.mkPen('#e5e9f0', width=1, style=Qt.PenStyle.DashLine))
        self.plt_osc_x.plot([f_osc_mhz], [x_tot[idx0]], pen=None, symbol='o', symbolSize=9, symbolBrush='#51cf66')

        # Plot 3: Leeson's Phase Noise
        self.plt_osc_pn.clear()
        self.plt_osc_pn.plot(fm_log, l_dbc, pen=pg.mkPen('#cc5de8', width=2.8), name="Leeson SSB Phase Noise L(fm)")
        if 100.0 <= fc_hz <= 1e7:
            self.plt_osc_pn.addLine(x=np.log10(fc_hz), pen=pg.mkPen('#fcc419', width=1.3, style=Qt.PenStyle.DashLine))
        if 100.0 <= f_half_bw <= 1e7:
            self.plt_osc_pn.addLine(x=np.log10(f_half_bw), pen=pg.mkPen('#51cf66', width=1.3, style=Qt.PenStyle.DashLine))

    # =========================================================================
    # TAB 13: PLL FREQUENCY SYNTHESIZER, LOOP FILTER & PHASE NOISE DESIGNER
    # =========================================================================
    def init_tab_pll(self):
        tab = QWidget()
        layout = QHBoxLayout(tab)
        splitter = QSplitter(Qt.Orientation.Horizontal)
        layout.addWidget(splitter)

        ctrl = QWidget()
        cl = QVBoxLayout(ctrl)

        pll_grp = QGroupBox("Type-II Charge-Pump PLL & Loop Filter Inputs")
        gl = QGridLayout(pll_grp)

        self.cmb_pll_ord = QComboBox()
        self.cmb_pll_ord.addItems([
            "2nd-Order Passive Filter (R1, C1, C2)",
            "3rd-Order Passive Filter (R1, C1, C2, R3, C3)"
        ])
        self.cmb_pll_ord.currentIndexChanged.connect(self.update_pll_analysis)

        self.sp_pll_fpfd = self.make_dspin(50.0, 0.01, 1000.0, 5.0, " MHz (PFD f_pfd)")
        self.sp_pll_fvco = self.make_dspin(2400.0, 1.0, 100000.0, 50.0, " MHz (VCO f_vco)")
        self.sp_pll_icp = self.make_dspin(2.50, 0.05, 50.0, 0.25, " mA (I_cp)")
        self.sp_pll_kvco = self.make_dspin(40.0, 0.5, 5000.0, 5.0, " MHz/V (K_vco)")
        self.sp_pll_bw = self.make_dspin(100.0, 0.5, 50000.0, 10.0, " kHz (Loop BW fc)")
        self.sp_pll_pm = self.make_dspin(55.0, 20.0, 75.0, 2.0, " deg (Phase Margin)")
        self.sp_pll_p3ratio = self.make_dspin(5.0, 2.5, 30.0, 0.5, " × fc (3rd Pole)")

        pll_fields = [
            ("Filter Architecture:", self.cmb_pll_ord),
            ("PFD Frequency:", self.sp_pll_fpfd),
            ("Target VCO Freq:", self.sp_pll_fvco),
            ("Charge Pump Icp:", self.sp_pll_icp),
            ("VCO Gain Kvco:", self.sp_pll_kvco),
            ("Target Loop BW fc:", self.sp_pll_bw),
            ("Target Phase Margin:", self.sp_pll_pm),
            ("3rd-Order Pole Ratio:", self.sp_pll_p3ratio),
        ]
        for idx, (lbl, w) in enumerate(pll_fields):
            gl.addWidget(QLabel(lbl), idx, 0)
            gl.addWidget(w, idx, 1)
            if hasattr(w, 'valueChanged'):
                w.valueChanged.connect(self.update_pll_analysis)
        cl.addWidget(pll_grp)

        # Noise Sources & Integration Band
        pn_grp = QGroupBox("Noise Source Profiles & Jitter Integration Band")
        nl = QGridLayout(pn_grp)

        self.sp_pll_fom = self.make_dspin(-225.0, -250.0, -180.0, 1.0, " dBc/Hz (PFD FoM)")
        self.sp_pll_pfd1f = self.make_dspin(-118.0, -160.0, -60.0, 2.0, " dBc/Hz (PFD 1/f@10k)")
        self.sp_pll_vcopn = self.make_dspin(-125.0, -165.0, -70.0, 2.0, " dBc/Hz (VCO @1M)")
        self.sp_pll_vcofc = self.make_dspin(50.0, 0.5, 5000.0, 5.0, " kHz (VCO 1/f fc)")
        self.sp_pll_vcoflr = self.make_dspin(-160.0, -180.0, -110.0, 2.0, " dBc/Hz (VCO Floor)")
        self.sp_pll_fint1 = self.make_dspin(1.0, 0.1, 1000.0, 0.5, " kHz (Jitter f_min)")
        self.sp_pll_fint2 = self.make_dspin(10.0, 0.05, 100.0, 1.0, " MHz (Jitter f_max)")

        pn_fields = [
            ("PFD Norm. Floor FoM:", self.sp_pll_fom),
            ("PFD 1/f Norm @10kHz:", self.sp_pll_pfd1f),
            ("VCO PN @ 1 MHz:", self.sp_pll_vcopn),
            ("VCO 1/f Corner:", self.sp_pll_vcofc),
            ("VCO Thermal Floor:", self.sp_pll_vcoflr),
            ("Jitter Band Start:", self.sp_pll_fint1),
            ("Jitter Band Stop:", self.sp_pll_fint2),
        ]
        for idx, (lbl, w) in enumerate(pn_fields):
            nl.addWidget(QLabel(lbl), idx, 0)
            nl.addWidget(w, idx, 1)
            w.valueChanged.connect(self.update_pll_analysis)
        cl.addWidget(pn_grp)

        self.txt_pll_readout = QTextEdit()
        self.txt_pll_readout.setReadOnly(True)
        cl.addWidget(self.txt_pll_readout)

        # Right Plots: Bode Gain, Bode Phase, Composite Closed-Loop Phase Noise
        plt_w = QWidget()
        pl = QGridLayout(plt_w)

        self.plt_pll_bode_mag = pg.PlotWidget(title="Open-Loop Bode Magnitude |G(jω)| (dB)")
        self.plt_pll_bode_mag.setLabel('bottom', 'Log10(Offset Freq [Hz])')
        self.plt_pll_bode_mag.setLabel('left', 'Open-Loop Gain', units='dB')
        self.plt_pll_bode_mag.showGrid(x=True, y=True, alpha=0.3)
        self.plt_pll_bode_mag.addLegend()

        self.plt_pll_bode_ph = pg.PlotWidget(title="Open-Loop Bode Phase ∠G(jω) & Phase Margin (deg)")
        self.plt_pll_bode_ph.setLabel('bottom', 'Log10(Offset Freq [Hz])')
        self.plt_pll_bode_ph.setLabel('left', 'Phase', units='deg')
        self.plt_pll_bode_ph.showGrid(x=True, y=True, alpha=0.3)
        self.plt_pll_bode_ph.addLegend()

        self.plt_pll_pn = pg.PlotWidget(title="Closed-Loop Composite SSB Phase Noise (PFD + VCO + All Filter Resistors)")
        self.plt_pll_pn.setLabel('bottom', 'Log10(Offset Freq [Hz])  [3=1kHz, 5=100kHz, 7=10MHz]')
        self.plt_pll_pn.setLabel('left', 'SSB Phase Noise', units='dBc/Hz')
        self.plt_pll_pn.showGrid(x=True, y=True, alpha=0.3)
        self.plt_pll_pn.addLegend()

        pl.addWidget(self.plt_pll_bode_mag, 0, 0)
        pl.addWidget(self.plt_pll_bode_ph, 0, 1)
        pl.addWidget(self.plt_pll_pn, 1, 0, 1, 2)

        splitter.addWidget(ctrl)
        splitter.addWidget(plt_w)
        splitter.setSizes([410, 1110])

        self.tabs.addTab(tab, "13. PLL & Phase Noise")
        self.update_pll_analysis()

    def update_pll_analysis(self):
        is_3rd = (self.cmb_pll_ord.currentIndex() == 1)
        f_pfd = self.sp_pll_fpfd.value() * 1e6
        f_vco = self.sp_pll_fvco.value() * 1e6
        N_div = max(1.0, f_vco / max(f_pfd, 1.0))

        icp = self.sp_pll_icp.value() * 1e-3
        kvco_hz_v = self.sp_pll_kvco.value() * 1e6
        k_phi = icp / (2.0 * np.pi)
        k_v = 2.0 * np.pi * kvco_hz_v

        fc_hz = self.sp_pll_bw.value() * 1e3
        wc = 2.0 * np.pi * fc_hz
        pm_deg = self.sp_pll_pm.value()
        p3_ratio = self.sp_pll_p3ratio.value()

        if not (0 < f_pfd <= f_vco) or fc_hz >= f_pfd/2:
            self.txt_pll_readout.setText("Require fVCO >= fPFD > 0 and loop crossover < fPFD/2. Prefer fc << fPFD for continuous-time modeling.")
            return
        f_min_int=self.sp_pll_fint1.value()*1e3
        f_max_int=self.sp_pll_fint2.value()*1e6
        if f_max_int<=f_min_int:
            self.txt_pll_readout.setText("Jitter upper limit must exceed lower limit; no jitter computed.")
            return
        try:
            r1,c1,c2,r3,c3=pll_filter_values(fc_hz,pm_deg,k_phi,k_v,N_div,is_3rd,p3_ratio)
        except (ValueError,np.linalg.LinAlgError) as exc:
            self.txt_pll_readout.setText(f"Filter synthesis failed: {exc}. Reduce phase margin or increase added-pole ratio.")
            return
        f_off=np.unique(np.r_[np.geomspace(min(100.,f_min_int,fc_hz/100),max(5e7,f_max_int,fc_hz*100),2200),f_min_int,f_max_int,fc_hz])
        f_log=np.log10(f_off)
        s=1j*2*np.pi*f_off
        z_lf,h_r1_to_vtune,h_r3_to_vtune=pll_filter_response(s,r1,c1,c2,r3,c3)

        G_open = (k_phi * k_v / (N_div * s)) * z_lf
        mag_db = 20.0 * np.log10(np.maximum(np.abs(G_open), 1e-15))
        phase_deg = np.rad2deg(np.unwrap(np.angle(G_open))) - 360.0
        # Ensure phase is wrapped nicely around -180 to -90 deg
        while np.max(phase_deg) > 0.0:
            phase_deg -= 360.0
        while np.max(phase_deg) < -360.0:
            phase_deg += 360.0

        # Exact synthesized target is included in the frequency grid.
        idx_cross=int(np.argmin(abs(f_off-fc_hz)))
        fc_actual_khz=fc_hz/1e3
        pm_actual_deg=180+phase_deg[idx_cross]
        if is_3rd:
            den=np.array([r1*r3*c1*c2*c3, r1*c1*(c2+c3)+r3*c3*(c1+c2), c1+c2+c3, 0., 0.])
        else:
            den=np.array([r1*c1*c2,c1+c2,0.,0.])
        den[-2:]+=np.array([k_phi*k_v/N_div*r1*c1,k_phi*k_v/N_div])
        poles=np.roots(den)
        loop_stable=bool(np.all(poles.real<0))

        # Closed-loop transfer functions
        H_lp = G_open / (1.0 + G_open)       # Low-pass (PFD / Ref)
        H_hp = 1.0 / (1.0 + G_open)          # High-pass (VCO)

        # Noise source spectral densities (SSB, linear rad^2/Hz)
        fom_db = self.sp_pll_fom.value()
        pfd_1f_10k_db = self.sp_pll_pfd1f.value()
        vco_1m_db = self.sp_pll_vcopn.value()
        vco_fc_hz = self.sp_pll_vcofc.value() * 1e3
        vco_flr_db = self.sp_pll_vcoflr.value()

        # 1. PFD/Ref in-band floor referred to VCO output
        l_pfd_flat_db = fom_db + 10.0 * np.log10(f_pfd) + 20.0 * np.log10(N_div)
        l_pfd_1f_db = pfd_1f_10k_db + 20.0 * np.log10(f_vco / 1e9) - 10.0 * np.log10(f_off / 1e4)
        l_pfd_open = (10.0 ** (l_pfd_flat_db / 10.0)) + (10.0 ** (l_pfd_1f_db / 10.0))
        l_pfd_cl = l_pfd_open * (np.abs(H_lp) ** 2)

        # 2. VCO free-running noise (1/f^3 + 1/f^2 + floor) shaped by H_hp
        l_vco_1m_lin = 10.0 ** (vco_1m_db / 10.0)
        vco_floor=10.0**(vco_flr_db/10.)
        if l_vco_1m_lin<=vco_floor:
            self.txt_pll_readout.setText("VCO noise at 1MHz must exceed the specified floor.")
            return
        l_vco_open = (l_vco_1m_lin-vco_floor)/(1+vco_fc_hz/1e6) * ((1e6 / f_off) ** 2) * (1.0 + vco_fc_hz / f_off) + vco_floor
        l_vco_cl = l_vco_open * (np.abs(H_hp) ** 2)

        # 3. Loop filter R1 thermal noise at VCO tuning port
        kT = 1.380649e-23 * 290.0
        s_v_r1=4*kT*r1*abs(h_r1_to_vtune)**2
        s_v_r3=4*kT*r3*abs(h_r3_to_vtune)**2
        l_r1_cl=.5*(s_v_r1+s_v_r3)*abs(k_v/s*H_hp)**2

        l_total = l_pfd_cl + l_vco_cl + l_r1_cl

        l_pfd_db = 10.0 * np.log10(np.maximum(l_pfd_cl, 1e-25))
        l_vco_db = 10.0 * np.log10(np.maximum(l_vco_cl, 1e-25))
        l_r1_db = 10.0 * np.log10(np.maximum(l_r1_cl, 1e-25))
        l_tot_db = 10.0 * np.log10(np.maximum(l_total, 1e-25))

        # Integrated RMS Phase Jitter over [f_int1, f_int2]
        # Both requested integration endpoints are explicitly included above.
        mask_int = (f_off >= f_min_int) & (f_off <= f_max_int)
        if np.sum(mask_int) >= 2:
            var_rad2 = 2.0 * float(_trapezoid(l_total[mask_int], f_off[mask_int]))
        else:
            var_rad2 = 0.0
        jitter_rad = np.sqrt(max(var_rad2, 0.0))
        jitter_deg = np.rad2deg(jitter_rad)
        jitter_fs = (jitter_rad / (2.0 * np.pi * f_vco)) * 1e15

        def fmt_cap(c_farads):
            if c_farads >= 1e-9:
                return f"{c_farads*1e9:.3f} nF"
            return f"{c_farads*1e12:.2f} pF"

        def fmt_res(r_ohms):
            if r_ohms >= 1e3:
                return f"{r_ohms/1e3:.3f} kΩ"
            return f"{r_ohms:.1f} Ω"

        r3_c3_line = f"3rd-Order R3/C3  : R3 = {fmt_res(r3)},  C3 = {fmt_cap(c3)}\n" if is_3rd else ""

        self.txt_pll_readout.setText(
            f"=== PLL LOOP FILTER & JITTER SUMMARY ===\n"
            f"Divider Ratio N  : {N_div:.2f}  (f_vco={f_vco/1e6:.1f} MHz)\n"
            f"Synthesized R1   : {fmt_res(r1)}\n"
            f"Synthesized C1   : {fmt_cap(c1)}\n"
            f"Synthesized C2   : {fmt_cap(c2)}\n"
            f"{r3_c3_line}"
            f"Achieved Loop BW : {fc_actual_khz:.2f} kHz\n"
            f"Achieved PM      : {pm_actual_deg:.2f}°  ({'STABLE poles' if loop_stable else 'UNSTABLE poles'})\n"
            f"Int. RMS Jitter  : {jitter_deg:.3f}° RMS  ({jitter_rad*1e3:.3f} mrad)\n"
            f"Time Jitter (RMS): {jitter_fs:.1f} fs  ({jitter_fs/1000.0:.3f} ps)\n"
            f"Integrated band: {f_min_int:.1f}..{f_max_int:.1f} Hz (SSB convention).\n"
            f"Continuous-time PLL approximation; divider N={N_div:.6g}. Filter fitted to actual loaded response.\n"
            + ("WARNING: fc > fPFD/10; sampled/charge-pump effects require separate validation.\n" if fc_hz>f_pfd/10 else "")
            + f"Tab 5 accepts RMS phase jitter only, NOT this spectral shape. Max pole real part={max(poles.real):.3g}/s"
        )

        # Plot 1: Bode Magnitude
        self.plt_pll_bode_mag.clear()
        self.plt_pll_bode_mag.plot(f_log, mag_db, pen=pg.mkPen('#51cf66', width=2.5), name="|G(jω)| (dB)")
        self.plt_pll_bode_mag.addLine(y=0.0, pen=pg.mkPen('#ff6b6b', width=1.2, style=Qt.PenStyle.DashLine))
        self.plt_pll_bode_mag.addLine(x=np.log10(fc_actual_khz * 1e3), pen=pg.mkPen('#e5e9f0', width=1, style=Qt.PenStyle.DotLine))

        # Plot 2: Bode Phase
        self.plt_pll_bode_ph.clear()
        self.plt_pll_bode_ph.plot(f_log, phase_deg, pen=pg.mkPen('#339af0', width=2.5), name="∠G(jω) (deg)")
        self.plt_pll_bode_ph.addLine(y=-180.0, pen=pg.mkPen('#ff6b6b', width=1.2, style=Qt.PenStyle.DashLine))
        self.plt_pll_bode_ph.addLine(x=np.log10(fc_actual_khz * 1e3), pen=pg.mkPen('#e5e9f0', width=1, style=Qt.PenStyle.DotLine))

        # Plot 3: Composite Closed-Loop Phase Noise
        self.plt_pll_pn.clear()
        self.plt_pll_pn.plot(f_log, l_tot_db, pen=pg.mkPen('#e5e9f0', width=2.8), name="Total Closed-Loop PN")
        self.plt_pll_pn.plot(f_log, l_pfd_db, pen=pg.mkPen('#51cf66', width=1.8, style=Qt.PenStyle.DashLine), name="PFD/Ref (Low-Pass)")
        self.plt_pll_pn.plot(f_log, l_vco_db, pen=pg.mkPen('#339af0', width=1.8, style=Qt.PenStyle.DashLine), name="VCO (High-Pass)")
        self.plt_pll_pn.plot(f_log, l_r1_db, pen=pg.mkPen('#fcc419', width=1.5, style=Qt.PenStyle.DotLine), name="Filter R1+R3 Thermal")
        self.plt_pll_pn.addLine(x=np.log10(fc_actual_khz * 1e3), pen=pg.mkPen('#ff6b6b', width=1.2, style=Qt.PenStyle.DashLine))
        self.plt_pll_pn.setYRange(-170.0, -55.0)

    # =========================================================================
    # TAB 14: TRANSISTOR STABILIZATION, DC BIAS & RF BIAS-TEE DESIGNER
    # =========================================================================
    def init_tab_stab_bias(self):
        tab = QWidget()
        layout = QHBoxLayout(tab)
        splitter = QSplitter(Qt.Orientation.Horizontal)
        layout.addWidget(splitter)

        # Left Scrollable/Compact Controls Column
        ctrl = QWidget()
        cl = QVBoxLayout(ctrl)

        # --- Group 1: Resistive Stabilization Network ---
        stab_grp = QGroupBox("1. Resistive Stabilization Network (Input & Output)")
        sl = QGridLayout(stab_grp)

        self.cmb_sb_src = QComboBox()
        self.cmb_sb_src.addItems([
            "Use Tab 10 FET Model",
            "Use Tab 1 Loaded Network (.s2p)"
        ])
        self.cmb_sb_src.currentIndexChanged.connect(self.update_stab_bias_analysis)

        self.cb_sb_rsin = QCheckBox("Input Series R_s,in:")
        self.sp_sb_rsin = self.make_dspin(10.0, 0.0, 1000.0, 1.0, " Ω")
        self.cb_sb_rpin = QCheckBox("Input Shunt R_p,in:")
        self.sp_sb_rpin = self.make_dspin(250.0, 10.0, 10000.0, 10.0, " Ω")
        self.cb_sb_rsout = QCheckBox("Output Series R_s,out:")
        self.sp_sb_rsout = self.make_dspin(15.0, 0.0, 1000.0, 1.0, " Ω")
        self.cb_sb_rpout = QCheckBox("Output Shunt R_p,out:")
        self.sp_sb_rpout = self.make_dspin(180.0, 10.0, 10000.0, 10.0, " Ω")

        # Enable output series resistor by default (low-NF best practice)
        self.cb_sb_rsout.setChecked(True)

        self.sp_sb_fdesign = self.make_dspin(2400.0, 10.0, 60000.0, 100.0, " MHz (Design f0)")
        btn_autostab = QPushButton("Auto-Stabilize (Min Output Penalty for K > 1.05)")
        btn_autostab.clicked.connect(self.auto_stabilize_device)

        sl.addWidget(QLabel("Active Device Source:"), 0, 0)
        sl.addWidget(self.cmb_sb_src, 0, 1)
        sl.addWidget(self.cb_sb_rsin, 1, 0)
        sl.addWidget(self.sp_sb_rsin, 1, 1)
        sl.addWidget(self.cb_sb_rpin, 2, 0)
        sl.addWidget(self.sp_sb_rpin, 2, 1)
        sl.addWidget(self.cb_sb_rsout, 3, 0)
        sl.addWidget(self.sp_sb_rsout, 3, 1)
        sl.addWidget(self.cb_sb_rpout, 4, 0)
        sl.addWidget(self.sp_sb_rpout, 4, 1)
        sl.addWidget(QLabel("Design Marker f0:"), 5, 0)
        sl.addWidget(self.sp_sb_fdesign, 5, 1)
        sl.addWidget(btn_autostab, 6, 0, 1, 2)

        for cb in (self.cb_sb_rsin, self.cb_sb_rpin, self.cb_sb_rsout, self.cb_sb_rpout):
            cb.stateChanged.connect(self.update_stab_bias_analysis)
        for sp in (self.sp_sb_rsin, self.sp_sb_rpin, self.sp_sb_rsout, self.sp_sb_rpout, self.sp_sb_fdesign):
            sp.valueChanged.connect(self.update_stab_bias_analysis)

        cl.addWidget(stab_grp)

        # --- Group 2: Active DC Bias Network Synthesizer ---
        bias_grp = QGroupBox("2. Transistor DC Bias Network Synthesizer")
        bl = QGridLayout(bias_grp)

        self.cmb_sb_biastype = QComboBox()
        self.cmb_sb_biastype.addItems([
            "BJT Voltage-Divider (Emitter Degeneration)",
            "FET Self-Bias (JFET / GaAs MESFET / pHEMT)"
        ])
        self.cmb_sb_biastype.currentIndexChanged.connect(self.update_stab_bias_analysis)

        self.sp_sb_vcc = self.make_dspin(12.0, 1.5, 60.0, 0.5, " V (Supply VCC/VDD)")
        self.sp_sb_vceq = self.make_dspin(5.0, 0.5, 50.0, 0.5, " V (Target VCEQ/VDSQ)")
        self.sp_sb_icq = self.make_dspin(25.0, 0.5, 2000.0, 5.0, " mA (Target ICQ/IDQ)")
        self.sp_sb_beta = self.make_dspin(100.0, 5.0, 1000.0, 10.0, " (BJT β / hFE)")
        self.sp_sb_vbe = self.make_dspin(0.70, 0.20, 1.50, 0.05, " V (BJT VBE)")
        self.sp_sb_ve = self.make_dspin(1.50, 0.10, 20.0, 0.10, " V (Emitter VE)")
        self.sp_sb_idss = self.make_dspin(80.0, 1.0, 5000.0, 5.0, " mA (FET IDSS)")
        self.sp_sb_vp = self.make_dspin(-2.0, -15.0, -0.1, 0.1, " V (FET Pinch-Off Vp)")

        bias_fields = [
            ("Bias Topology:", self.cmb_sb_biastype),
            ("DC Supply Voltage:", self.sp_sb_vcc),
            ("Quiescent VCEQ/VDSQ:", self.sp_sb_vceq),
            ("Quiescent ICQ/IDQ:", self.sp_sb_icq),
            ("BJT Current Gain β:", self.sp_sb_beta),
            ("BJT VBE Drop:", self.sp_sb_vbe),
            ("BJT Emitter VE:", self.sp_sb_ve),
            ("FET IDSS:", self.sp_sb_idss),
            ("FET Pinch-Off Vp:", self.sp_sb_vp),
        ]
        for idx, (lbl, w) in enumerate(bias_fields):
            bl.addWidget(QLabel(lbl), idx, 0)
            bl.addWidget(w, idx, 1)
            if hasattr(w, 'valueChanged'):
                w.valueChanged.connect(self.update_stab_bias_analysis)

        cl.addWidget(bias_grp)

        # --- Group 3: RF Bias-Tee & Isolation Network ---
        bt_grp = QGroupBox("3. RF Bias-Tee (Lumped vs λ/4 Distributed)")
        tl = QGridLayout(bt_grp)

        self.cmb_sb_bttype = QComboBox()
        self.cmb_sb_bttype.addItems([
            "Lumped Bias-Tee (RF Choke + DC Block)",
            "Distributed λ/4 High-Z Line + Open Stub"
        ])
        self.cmb_sb_bttype.currentIndexChanged.connect(self.update_stab_bias_analysis)

        self.sp_sb_lrfc = self.make_dspin(47.0, 0.5, 100000.0, 5.0, " nH (Choke L_rfc)")
        self.sp_sb_cpar = self.make_dspin(0.08, 0.001, 50.0, 0.01, " pF (Choke C_par)", decimals=3)
        self.sp_sb_cblk = self.make_dspin(100.0, 0.5, 100000.0, 10.0, " pF (DC Block C_blk)")
        self.sp_sb_lesl = self.make_dspin(0.35, 0.0, 20.0, 0.05, " nH (Cap ESL)")
        self.sp_sb_zhigh = self.make_dspin(110.0, 55.0, 200.0, 5.0, " Ω (λ/4 High-Zc)")
        self.sp_sb_zstub = self.make_dspin(25.0, 5.0, 80.0, 5.0, " Ω (λ/4 Open Stub)")

        bt_fields = [
            ("Bias-Tee Type:", self.cmb_sb_bttype),
            ("RF Choke L_rfc:", self.sp_sb_lrfc),
            ("Choke Parasitic C_par:", self.sp_sb_cpar),
            ("DC Block Cap C_blk:", self.sp_sb_cblk),
            ("Block Cap ESL:", self.sp_sb_lesl),
            ("λ/4 Line Z_high:", self.sp_sb_zhigh),
            ("λ/4 Open Stub Z_stub:", self.sp_sb_zstub),
        ]
        for idx, (lbl, w) in enumerate(bt_fields):
            tl.addWidget(QLabel(lbl), idx, 0)
            tl.addWidget(w, idx, 1)
            if hasattr(w, 'valueChanged'):
                w.valueChanged.connect(self.update_stab_bias_analysis)

        cl.addWidget(bt_grp)

        self.txt_sb_readout = QTextEdit()
        self.txt_sb_readout.setReadOnly(True)
        cl.addWidget(self.txt_sb_readout)

        # Right side: 3 Plots (Stabilization K/mu, Gain Penalty, Bias-Tee S21/S11/Isolation)
        plt_w = QWidget()
        pl = QGridLayout(plt_w)

        self.plt_sb_stab = pg.PlotWidget(title="Stability Improvement: Original vs Stabilized Rollett K & μ")
        self.plt_sb_stab.setLabel('bottom', 'Frequency', units='MHz')
        self.plt_sb_stab.setLabel('left', 'Stability Factor')
        self.plt_sb_stab.showGrid(x=True, y=True, alpha=0.3)
        self.plt_sb_stab.addLegend()

        self.plt_sb_gain = pg.PlotWidget(title="Gain Penalty: Original vs Stabilized MAG/MSG & |S21|² (dB)")
        self.plt_sb_gain.setLabel('bottom', 'Frequency', units='MHz')
        self.plt_sb_gain.setLabel('left', 'Gain', units='dB')
        self.plt_sb_gain.showGrid(x=True, y=True, alpha=0.3)
        self.plt_sb_gain.addLegend()

        self.plt_sb_biastee = pg.PlotWidget(title="RF Bias-Tee Frequency Response: Insertion Loss |S21|, Return Loss |S11| & RF-to-DC Isolation")
        self.plt_sb_biastee.setLabel('bottom', 'Frequency', units='MHz')
        self.plt_sb_biastee.setLabel('left', 'Magnitude', units='dB')
        self.plt_sb_biastee.showGrid(x=True, y=True, alpha=0.3)
        self.plt_sb_biastee.addLegend()

        pl.addWidget(self.plt_sb_stab, 0, 0)
        pl.addWidget(self.plt_sb_gain, 0, 1)
        pl.addWidget(self.plt_sb_biastee, 1, 0, 1, 2)

        splitter.addWidget(ctrl)
        splitter.addWidget(plt_w)
        splitter.setSizes([430, 1090])

        self.tabs.addTab(tab, "14. Stabilization & Bias")
        self.update_stab_bias_analysis()

    def s_to_abcd_2port(self, s_mat, z0=50.0):
        n = s_mat.shape[0]
        abcd = np.zeros((n, 2, 2), dtype=complex)
        s11 = s_mat[:, 0, 0]
        s12 = s_mat[:, 0, 1]
        s21 = s_mat[:, 1, 0]
        s22 = s_mat[:, 1, 1]
        if np.any(np.abs(s21)<1e-12):
            raise ValueError("ABCD cascade undefined at S21=0 (or one-port data); select a transmissive two-port network")
        denom = 2.0*s21
        abcd[:, 0, 0] = ((1.0 + s11) * (1.0 - s22) + s12 * s21) / denom
        abcd[:, 0, 1] = z0 * ((1.0 + s11) * (1.0 + s22) - s12 * s21) / denom
        abcd[:, 1, 0] = ((1.0 - s11) * (1.0 - s22) - s12 * s21) / (denom * z0)
        abcd[:, 1, 1] = ((1.0 - s11) * (1.0 + s22) + s12 * s21) / denom
        return abcd

    def abcd_to_s_2port(self, abcd, z0=50.0):
        A = abcd[:, 0, 0]
        B = abcd[:, 0, 1]
        C = abcd[:, 1, 0]
        D = abcd[:, 1, 1]
        denom = A + B / z0 + C * z0 + D
        denom = np.where(np.abs(denom) < 1e-15, 1e-15, denom)
        s_mat = np.zeros_like(abcd)
        s_mat[:, 0, 0] = (A + B / z0 - C * z0 - D) / denom
        s_mat[:, 0, 1] = 2.0 * (A * D - B * C) / denom
        s_mat[:, 1, 0] = 2.0 / denom
        s_mat[:, 1, 1] = (-A + B / z0 - C * z0 + D) / denom
        return s_mat

    def cascade_stabilization(self, s_dev, z0, rs_in, rp_in, rs_out, rp_out):
        abcd_dev = self.s_to_abcd_2port(s_dev, z0=z0)
        M_in = np.eye(2, dtype=complex)
        if rp_in is not None and rp_in > 0.0:
            M_in = M_in @ np.array([[1.0, 0.0], [1.0 / rp_in, 1.0]], dtype=complex)
        if rs_in is not None and rs_in > 0.0:
            M_in = M_in @ np.array([[1.0, rs_in], [0.0, 1.0]], dtype=complex)

        M_out = np.eye(2, dtype=complex)
        if rs_out is not None and rs_out > 0.0:
            M_out = M_out @ np.array([[1.0, rs_out], [0.0, 1.0]], dtype=complex)
        if rp_out is not None and rp_out > 0.0:
            M_out = M_out @ np.array([[1.0, 0.0], [1.0 / rp_out, 1.0]], dtype=complex)

        abcd_tot = np.einsum("ij,njk,kl->nil", M_in, abcd_dev, M_out)
        return self.abcd_to_s_2port(abcd_tot, z0=z0)

    def calc_k_mu_gain(self, s_mat):
        s11 = s_mat[:, 0, 0]
        s12 = s_mat[:, 0, 1]
        s21 = s_mat[:, 1, 0]
        s22 = s_mat[:, 1, 1]
        delta = s11 * s22 - s12 * s21
        abs_delta = np.abs(delta)
        s12_s21 = np.abs(s12 * s21)
        K = (1.0 - np.abs(s11) ** 2 - np.abs(s22) ** 2 + abs_delta ** 2) / np.maximum(2.0 * s12_s21, 1e-12)
        mu = (1.0 - np.abs(s11) ** 2) / np.maximum(np.abs(s22 - delta * np.conj(s11)) + s12_s21, 1e-12)
        ratio = np.abs(s21) / np.maximum(np.abs(s12), 1e-12)
        uncond = (K > 1.0) & (abs_delta < 1.0)
        mag_lin = np.where(uncond, ratio * (K - np.sqrt(np.maximum(K ** 2 - 1.0, 0.0))), ratio)
        mag_msg_db = 10.0 * np.log10(np.maximum(mag_lin, 1e-12))
        s21_db = 20.0 * np.log10(np.maximum(np.abs(s21), 1e-12))
        return K, mu, abs_delta, mag_msg_db, s21_db

    def get_stab_source_network(self):
        use_tab1 = (self.cmb_sb_src.currentIndex() == 1) and (self.net_freqs_mhz is not None) and (self.net_s is not None)
        if use_tab1:
            return self.net_freqs_mhz, self.net_s, self.net_z0, "Tab 1 Network (.s2p)"
        freqs_mhz = np.linspace(100.0, 12000.0, 300)
        s_mat = self.compute_fet_s_params(freqs_mhz, z0=50.0)
        return freqs_mhz, s_mat, 50.0, "Tab 10 GaAs/GaN FET"

    def auto_stabilize_device(self):
        freqs_mhz, s_dev, z0, _ = self.get_stab_source_network()
        # Search output series R_s,out first (preserves LNA Noise Figure), then shunt R_p,out
        best_rs = None
        for rs_try in np.linspace(1.0, 250.0, 250):
            s_try = self.cascade_stabilization(s_dev, z0, None, None, rs_try, None)
            K, _, ad, _, _ = self.calc_k_mu_gain(s_try)
            if np.all((K > 1.05) & (ad < 0.99)):
                best_rs = float(rs_try)
                break

        self.cb_sb_rsin.blockSignals(True)
        self.cb_sb_rpin.blockSignals(True)
        self.cb_sb_rsout.blockSignals(True)
        self.cb_sb_rpout.blockSignals(True)
        self.sp_sb_rsout.blockSignals(True)
        self.sp_sb_rpout.blockSignals(True)

        self.cb_sb_rsin.setChecked(False)
        self.cb_sb_rpin.setChecked(False)

        if best_rs is not None:
            self.cb_sb_rsout.setChecked(True)
            self.cb_sb_rpout.setChecked(False)
            self.sp_sb_rsout.setValue(best_rs)
        else:
            # Try combined output series + shunt
            found_combo = False
            for rp_try in [300.0, 200.0, 150.0, 100.0, 75.0, 50.0]:
                for rs_try in np.linspace(5.0, 150.0, 60):
                    s_try = self.cascade_stabilization(s_dev, z0, None, None, rs_try, rp_try)
                    K, _, ad, _, _ = self.calc_k_mu_gain(s_try)
                    if np.all((K > 1.05) & (ad < 0.99)):
                        self.cb_sb_rsout.setChecked(True)
                        self.cb_sb_rpout.setChecked(True)
                        self.sp_sb_rsout.setValue(float(rs_try))
                        self.sp_sb_rpout.setValue(float(rp_try))
                        found_combo = True
                        break
                if found_combo:
                    break

        self.cb_sb_rsin.blockSignals(False)
        self.cb_sb_rpin.blockSignals(False)
        self.cb_sb_rsout.blockSignals(False)
        self.cb_sb_rpout.blockSignals(False)
        self.sp_sb_rsout.blockSignals(False)
        self.sp_sb_rpout.blockSignals(False)
        self.update_stab_bias_analysis()

    def update_stab_bias_analysis(self):
        # --- PART 1: RESISTIVE STABILIZATION ---
        freqs_mhz, s_dev, z0, src_name = self.get_stab_source_network()
        rs_in = self.sp_sb_rsin.value() if self.cb_sb_rsin.isChecked() else None
        rp_in = self.sp_sb_rpin.value() if self.cb_sb_rpin.isChecked() else None
        rs_out = self.sp_sb_rsout.value() if self.cb_sb_rsout.isChecked() else None
        rp_out = self.sp_sb_rpout.value() if self.cb_sb_rpout.isChecked() else None

        try:
            s_stab = self.cascade_stabilization(s_dev, z0, rs_in, rp_in, rs_out, rp_out)
        except (ValueError,np.linalg.LinAlgError) as exc:
            self.txt_sb_readout.setText(f"Stabilization analysis unavailable: {exc}")
            return
        K_orig, mu_orig, ad_orig, mag_orig, s21_orig = self.calc_k_mu_gain(s_dev)
        K_stab, mu_stab, ad_stab, mag_stab, s21_stab = self.calc_k_mu_gain(s_stab)

        f0_mhz = self.sp_sb_fdesign.value()
        idx0 = int(np.argmin(np.abs(freqs_mhz - f0_mhz)))
        fm = freqs_mhz[idx0]

        min_k_orig = float(np.min(K_orig))
        min_k_stab = float(np.min(K_stab))
        is_bb_stable = bool(np.all((K_stab > 1.0) & (ad_stab < 1.0)))
        gain_pen_db = float(mag_orig[idx0] - mag_stab[idx0])

        # Matched input-network insertion loss only, NOT full amplifier NF penalty
        nf_pen_db = 0.0
        if (rs_in is not None and rs_in > 0.0) or (rp_in is not None and rp_in > 0.0):
            M_in = np.eye(2, dtype=complex)
            if rp_in is not None and rp_in > 0.0:
                M_in = M_in @ np.array([[1.0, 0.0], [1.0 / rp_in, 1.0]], dtype=complex)
            if rs_in is not None and rs_in > 0.0:
                M_in = M_in @ np.array([[1.0, rs_in], [0.0, 1.0]], dtype=complex)
            s_in_net = self.abcd_to_s_2port(M_in[None, :, :], z0=z0)[0]
            nf_pen_db = -20.0 * np.log10(max(abs(s_in_net[1, 0]), 1e-12))

        # Plot 1: Stability K & mu
        self.plt_sb_stab.clear()
        self.plt_sb_stab.plot(freqs_mhz, np.clip(K_orig, -1.0, 6.0), pen=pg.mkPen('#868e96', width=1.8, style=Qt.PenStyle.DashLine), name="Original K")
        self.plt_sb_stab.plot(freqs_mhz, np.clip(K_stab, -1.0, 6.0), pen=pg.mkPen('#51cf66', width=2.5), name="Stabilized K")
        self.plt_sb_stab.plot(freqs_mhz, np.clip(mu_stab, -1.0, 6.0), pen=pg.mkPen('#339af0', width=2.0), name="Stabilized μ")
        self.plt_sb_stab.addLine(y=1.0, pen=pg.mkPen('#ff6b6b', width=1.2, style=Qt.PenStyle.DotLine))
        self.plt_sb_stab.addLine(x=fm, pen=pg.mkPen('#e5e9f0', width=1, style=Qt.PenStyle.DashLine))

        # Plot 2: Gain Penalty
        self.plt_sb_gain.clear()
        self.plt_sb_gain.plot(freqs_mhz, mag_orig, pen=pg.mkPen('#868e96', width=1.8, style=Qt.PenStyle.DashLine), name="Orig MAG/MSG")
        self.plt_sb_gain.plot(freqs_mhz, mag_stab, pen=pg.mkPen('#51cf66', width=2.5), name="Stab MAG/MSG")
        self.plt_sb_gain.plot(freqs_mhz, s21_stab, pen=pg.mkPen('#fcc419', width=2.0), name="Stab |S21|²")
        self.plt_sb_gain.addLine(x=fm, pen=pg.mkPen('#e5e9f0', width=1, style=Qt.PenStyle.DashLine))

        # --- PART 2: DC BIAS NETWORK SYNTHESIS ---
        vcc = self.sp_sb_vcc.value()
        vceq = self.sp_sb_vceq.value()
        icq_a = self.sp_sb_icq.value() * 1e-3
        is_bjt = (self.cmb_sb_biastype.currentIndex() == 0)

        if is_bjt:
            beta = self.sp_sb_beta.value()
            vbe = self.sp_sb_vbe.value()
            ve=self.sp_sb_ve.value()
            if ve<0 or vcc<=vceq+ve or vcc<=ve+vbe:
                self.txt_sb_readout.setText("Infeasible BJT bias: require VCC>VCE+VE and VCC>VE+VBE. Inputs were not changed.")
                return
            ib_a = icq_a / beta
            ie_a = icq_a + ib_a
            re_ohm = ve / max(ie_a, 1e-9)
            rc_ohm = max(0.0, (vcc - vceq - ve) / max(icq_a, 1e-9))
            vb = ve + vbe
            # Stiff voltage divider: I_div = 10 * I_B
            i_div = 10.0 * ib_a
            r2_ohm = vb / max(i_div, 1e-9)
            r1_ohm = max(0.0, (vcc - vb) / max(i_div + ib_a, 1e-9))
            r_th = (r1_ohm * r2_ohm) / max(r1_ohm + r2_ohm, 1e-9)
            stab_s = (1.0 + beta) / (1.0 + beta * (re_ohm / max(re_ohm + r_th, 1e-9)))
            p_dev_mw = vceq * icq_a * 1e3
            p_tot_mw = vcc * (icq_a + i_div + ib_a) * 1e3
            bias_summary = (
                f"--- DC BIAS: BJT VOLTAGE-DIVIDER ---\n"
                f"RC = {rc_ohm:.1f} Ω,  RE = {re_ohm:.1f} Ω\n"
                f"R1 = {r1_ohm/1e3:.2f} kΩ,  R2 = {r2_ohm/1e3:.2f} kΩ (VB={vb:.2f} V)\n"
                f"Thermal Stability S = {stab_s:.2f} | P_dev={p_dev_mw:.1f} mW, P_DC={p_tot_mw:.1f} mW"
            )
        else:
            idss_a=self.sp_sb_idss.value()*1e-3
            vp = self.sp_sb_vp.value()
            if not (0<icq_a<=idss_a) or vp>=0:
                self.txt_sb_readout.setText("Infeasible depletion-FET self bias: require 0<IDQ<=IDSS and VP<0. Inputs were not changed.")
                return
            vgsq = vp * (1.0 - np.sqrt(icq_a / idss_a))
            rs_ohm = abs(vgsq) / max(icq_a, 1e-9)
            if vcc<=vceq+abs(vgsq):
                self.txt_sb_readout.setText("Infeasible FET bias: VCC must exceed VDS+VS")
                return
            rd_ohm = (vcc-vceq-abs(vgsq))/icq_a
            p_dev_mw = vceq * icq_a * 1e3
            p_tot_mw = vcc * icq_a * 1e3
            bias_summary = (
                f"--- DC BIAS: FET SELF-BIAS ---\n"
                f"Required VGSQ = {vgsq:.3f} V (IDQ/IDSS = {100*icq_a/idss_a:.1f}%)\n"
                f"RS = {rs_ohm:.1f} Ω,  RD = {rd_ohm:.1f} Ω,  RG = 100 kΩ (DC Gnd)\n"
                f"Power: P_dev = {p_dev_mw:.1f} mW,  Total P_DC = {p_tot_mw:.1f} mW"
            )

        # --- PART 3: RF BIAS-TEE FREQUENCY RESPONSE ---
        is_lumped = (self.cmb_sb_bttype.currentIndex() == 0)
        f_bt_mhz = np.linspace(10.0, max(6000.0, f0_mhz * 2.5), 500)
        w_bt = 2.0 * np.pi * f_bt_mhz * 1e6

        if is_lumped:
            l_rfc = self.sp_sb_lrfc.value() * 1e-9
            c_par = self.sp_sb_cpar.value() * 1e-12
            c_blk = self.sp_sb_cblk.value() * 1e-12
            l_esl = self.sp_sb_lesl.value() * 1e-9

            # Choke parallel RLC model (R_dc = 0.5 Ohm)
            z_ind = 0.5 + 1j * w_bt * l_rfc
            y_choke = (1.0 / z_ind) + 1j * w_bt * c_par
            z_choke = 1.0 / y_choke

            # DC block series RLC model (ESR = 0.15 Ohm)
            z_blk = 0.15 + 1j * w_bt * l_esl + 1.0 / (1j * w_bt * c_blk)

            # Shunt branch impedance to DC port (terminated in Z0=50 Ohm RF bypass/supply)
            z_shunt_dc = z_choke + z0
            # Exact 2-port ABCD: Series z_blk -> Shunt z_shunt_dc
            A = 1.0 + z_blk / z_shunt_dc
            B = z_blk
            C = 1.0 / z_shunt_dc
            D = np.ones_like(w_bt, dtype=complex)
            srf_mhz = (1.0 / (2.0 * np.pi * np.sqrt(l_rfc * c_par))) / 1e6
            bt_note = f"Choke SRF = {srf_mhz:.1f} MHz"
        else:
            z_hi = self.sp_sb_zhigh.value()
            z_st = self.sp_sb_zstub.value()
            # Quarter-wave electrical length at f0_mhz
            theta_bt = (np.pi / 2.0) * (f_bt_mhz / max(f0_mhz, 1.0))
            # Open-circuited lambda/4 stub at the DC feed node presents Z_stub = -j*Z_st*cot(theta)
            sin_t = np.where(np.abs(np.sin(theta_bt)) < 1e-6, 1e-6, np.sin(theta_bt))
            cos_t = np.cos(theta_bt)
            z_stub_in = -1j * z_st * (cos_t / sin_t) + 0.1  # small loss
            # Parallel combination of stub and 50-ohm DC supply port
            z_dc_term = (z_stub_in * z0) / (z_stub_in + z0)
            # Transform z_dc_term through lambda/4 high-Z line of Z_hi
            tan_t = np.where(np.abs(cos_t) < 1e-6, 1e6, sin_t / cos_t)
            z_shunt_dc = z_hi * (z_dc_term + 1j * z_hi * tan_t) / (z_hi + 1j * z_dc_term * tan_t)
            # Ideal coupling cap in series
            z_blk = 1.0 / (1j * w_bt * 100e-12)
            A = 1.0 + z_blk / z_shunt_dc
            B = z_blk
            C = 1.0 / z_shunt_dc
            D = np.ones_like(w_bt, dtype=complex)
            bt_note = f"λ/4 Resonance @ {f0_mhz:.1f} MHz"

        denom_bt = A + B / z0 + C * z0 + D
        s21_bt = 2.0 / denom_bt
        s11_bt = (A + B / z0 - C * z0 - D) / denom_bt
        # RF-to-DC port leakage voltage ratio |S31|
        if is_lumped:
            # Node voltage after C_blk is V_node = 0.5 * V_s * (1 + s11_bt) * (z_shunt_dc || z0) / (z_blk + (z_shunt_dc || z0))
            z_node = (z_shunt_dc * z0) / (z_shunt_dc + z0)
            v_node_ratio = 2.0 * z_node / (z0 + z_blk + z_node)
            s31_bt = v_node_ratio * (z0 / z_shunt_dc)
        else:
            # Transfer through high-Z line to DC port
            z_node = (z_shunt_dc * z0) / (z_shunt_dc + z0)
            v_node_ratio = 2.0 * z_node / (z0 + z_blk + z_node)
            v_dc_div = z_dc_term / (z_dc_term * np.cos(theta_bt) + 1j * z_hi * np.sin(theta_bt) + 1e-12)
            s31_bt = v_node_ratio * v_dc_div

        eps = 1e-12
        s21_bt_db = 20.0 * np.log10(np.maximum(np.abs(s21_bt), eps))
        s11_bt_db = 20.0 * np.log10(np.maximum(np.abs(s11_bt), eps))
        s31_bt_db = 20.0 * np.log10(np.maximum(np.abs(s31_bt), eps))

        idx_bt0 = int(np.argmin(np.abs(f_bt_mhz - f0_mhz)))

        self.plt_sb_biastee.clear()
        self.plt_sb_biastee.plot(f_bt_mhz, s21_bt_db, pen=pg.mkPen('#51cf66', width=2.5), name="RF Path |S21| (dB)")
        self.plt_sb_biastee.plot(f_bt_mhz, s11_bt_db, pen=pg.mkPen('#339af0', width=1.8), name="Return Loss |S11| (dB)")
        self.plt_sb_biastee.plot(f_bt_mhz, s31_bt_db, pen=pg.mkPen('#ff6b6b', width=2.2, style=Qt.PenStyle.DashLine), name="RF-to-DC Isolation |S31| (dB)")
        self.plt_sb_biastee.addLine(x=f0_mhz, pen=pg.mkPen('#e5e9f0', width=1, style=Qt.PenStyle.DotLine))
        self.plt_sb_biastee.setYRange(-65.0, 3.0)

        self.txt_sb_readout.setText(
            f"=== STABILIZATION ({src_name}) @ {fm:.1f} MHz ===\n"
            f"Min Band K       : {min_k_orig:.3f} -> {min_k_stab:.3f} ({'stable at all sampled points' if is_bb_stable else 'not stable over sampled band'})\n"
            f"K @ {fm:.0f} MHz     : {K_orig[idx0]:.3f} -> {K_stab[idx0]:.3f} (μ = {mu_stab[idx0]:.3f})\n"
            f"Gain Penalty     : {gain_pen_db:.2f} dB  (Matched input IL: {nf_pen_db:.2f} dB; NF not calculated)\n"
            f"{bias_summary}\n"
            f"--- RF BIAS-TEE @ {f0_mhz:.1f} MHz ({bt_note}) ---\n"
            f"Insertion Loss   : {-s21_bt_db[idx_bt0]:.3f} dB | Return Loss: {-s11_bt_db[idx_bt0]:.1f} dB\n"
            f"RF-to-DC Isol.   : {-s31_bt_db[idx_bt0]:.1f} dB (positive convention)"
        )

    # =========================================================================
    # TAB 15: TWO-TONE NONLINEAR DISTORTION (IM3 / IIP3 / AM-AM & AM-PM)
    # =========================================================================
    def init_tab_nonlinear_imd(self):
        tab = QWidget()
        layout = QHBoxLayout(tab)
        splitter = QSplitter(Qt.Orientation.Horizontal)
        layout.addWidget(splitter)

        ctrl = QWidget()
        cl = QVBoxLayout(ctrl)

        nl_grp = QGroupBox("Nonlinear Behavioral Model & Two-Tone Inputs")
        gl = QGridLayout(nl_grp)

        self.cmb_nl_model = QComboBox()
        self.cmb_nl_model.addItems([
            "Cubic Polynomial (AM-AM OIP3 + optional AM-PM)",
            "Rapp SSPA Model (Solid-State PA)",
            "Saleh Behavioral Model (TWTA / GaN)"
        ])
        self.cmb_nl_model.currentIndexChanged.connect(self.update_nonlinear_imd_analysis)

        self.sp_nl_gain = self.make_dspin(18.0, 0.0, 60.0, 1.0, " dB (Small-Sig G0)")
        self.sp_nl_oip3 = self.make_dspin(35.0, -10.0, 75.0, 1.0, " dBm (Target OIP3)")
        self.sp_nl_psat = self.make_dspin(28.0, -10.0, 70.0, 1.0, " dBm (Sat. Psat)")
        self.sp_nl_rapp_p = self.make_dspin(2.0, 0.5, 10.0, 0.25, " (Rapp Smooth p)")
        self.sp_nl_ampm = self.make_dspin(12.0, -60.0, 60.0, 1.0, " deg (Max AM-PM)")
        self.sp_nl_pin = self.make_dspin(-5.0, -60.0, 40.0, 1.0, " dBm (Pin / Tone)")
        self.sp_nl_df = self.make_dspin(1.0, 0.01, 500.0, 0.5, " MHz (Tone Δf)")
        self.sp_nl_nf_flr = self.make_dspin(-110.0, -160.0, -50.0, 5.0, " dBm (Noise Floor)")

        nl_fields = [
            ("Behavioral Model:", self.cmb_nl_model),
            ("Linear Gain (G0):", self.sp_nl_gain),
            ("Poly Target OIP3:", self.sp_nl_oip3),
            ("Saturation Psat:", self.sp_nl_psat),
            ("Rapp Smoothness p:", self.sp_nl_rapp_p),
            ("AM-PM Shift Φmax:", self.sp_nl_ampm),
            ("Input Power/Tone:", self.sp_nl_pin),
            ("Tone Spacing (Δf):", self.sp_nl_df),
            ("Rx Noise Floor:", self.sp_nl_nf_flr),
        ]
        for idx, (lbl, w) in enumerate(nl_fields):
            gl.addWidget(QLabel(lbl), idx, 0)
            gl.addWidget(w, idx, 1)
            if hasattr(w, 'valueChanged'):
                w.valueChanged.connect(self.update_nonlinear_imd_analysis)

        cl.addWidget(nl_grp)

        self.txt_nl_readout = QTextEdit()
        self.txt_nl_readout.setReadOnly(True)
        cl.addWidget(self.txt_nl_readout)

        # Right 2x2 Plots: Two-Tone Spectrum, IP3 Intercept Curves, AM-AM, AM-PM + C/I3
        plt_w = QWidget()
        pl = QGridLayout(plt_w)

        self.plt_nl_spec = pg.PlotWidget(title="Two-Tone Output Spectrum (Fundamentals, IM3 & IM5)")
        self.plt_nl_spec.setLabel('bottom', 'Frequency Offset from Center f0', units='MHz')
        self.plt_nl_spec.setLabel('left', 'Output Power', units='dBm')
        self.plt_nl_spec.showGrid(x=True, y=True, alpha=0.3)

        self.plt_nl_ip3 = pg.PlotWidget(title="Intercept Curves: Fundamental (1:1), IM3 (3:1), IM5 (5:1) & OIP3 Crossing")
        self.plt_nl_ip3.setLabel('bottom', 'Input Power per Tone (Pin)', units='dBm')
        self.plt_nl_ip3.setLabel('left', 'Output Power per Tone', units='dBm')
        self.plt_nl_ip3.showGrid(x=True, y=True, alpha=0.3)
        self.plt_nl_ip3.addLegend()

        self.plt_nl_amam = pg.PlotWidget(title="Single-Tone AM-AM Characteristic: Pout & Gain Compression (P1dB)")
        self.plt_nl_amam.setLabel('bottom', 'Single-Tone Input Power (Pin)', units='dBm')
        self.plt_nl_amam.setLabel('left', 'Pout (dBm) / Gain (dB)')
        self.plt_nl_amam.showGrid(x=True, y=True, alpha=0.3)
        self.plt_nl_amam.addLegend()

        self.plt_nl_ampm = pg.PlotWidget(title="AM-PM Phase Conversion (deg) & Two-Tone C/I3 Ratio (dBc)")
        self.plt_nl_ampm.setLabel('bottom', 'Input Power (Pin)', units='dBm')
        self.plt_nl_ampm.setLabel('left', 'Phase Shift (deg) / C/I3 (dBc)')
        self.plt_nl_ampm.showGrid(x=True, y=True, alpha=0.3)
        self.plt_nl_ampm.addLegend()

        pl.addWidget(self.plt_nl_spec, 0, 0)
        pl.addWidget(self.plt_nl_ip3, 0, 1)
        pl.addWidget(self.plt_nl_amam, 1, 0)
        pl.addWidget(self.plt_nl_ampm, 1, 1)

        splitter.addWidget(ctrl)
        splitter.addWidget(plt_w)
        splitter.setSizes([400, 1120])

        self.tabs.addTab(tab, "15. Nonlinear IM3 & AM-PM")
        self.update_nonlinear_imd_analysis()

    def apply_behavioral_nl(self, x_env, model_idx, g_v, v_sat, v_oip3, rapp_p, ampm_max_deg):
        """Apply complex baseband memoryless nonlinearity to peak-voltage envelope x_env."""
        r = np.abs(x_env)
        ang = np.angle(x_env)
        ampm_max_rad = np.deg2rad(ampm_max_deg)

        if model_idx == 0:
            # Cubic Polynomial calibrated to exact textbook OIP3:
            # y_env = g_v * x - c3 * |x|^2 * x, with |c3| = (4/3) * g_v^3 / v_oip3^2?
            # Verify: for two-tone x = A(e^{-jw} + e^{+jw}), |x|^2 x = A^3(3 e^{-jw} + 3 e^{+jw} + e^{-j3w} + e^{+j3w})
            # Wait: real passband y = a1 v + a3 v^3 -> baseband equivalent has factor 3/4 on |x|^2 x:
            # Fundamental = a1 A, IM3 = (3/4) a3 A^3 -> they intersect when a1 A_ip3 = (3/4) |a3| A_ip3^3
            # => |a3| = (4/3) * a1 / A_iip3^2 = (4/3) * a1^3 / A_oip3^2, and baseband c3 = (3/4)|a3| = g_v^3 / v_oip3^2!
            # Let's check: with c3 = g_v^3 / v_oip3^2, IM3 = c3 * A^3 = g_v^3 A^3 / v_oip3^2 = (g_v A)^3 / v_oip3^2.
            # When g_v A = v_oip3, IM3 = v_oip3 = Fund! Exact!
            # And for single tone: y = g_v A - c3 A^3 = g_v A (1 - (g_v A / v_oip3)^2).
            # 1 dB compression: 1 - (g_v A / v_oip3)^2 = 10^(-1/20) = 0.89125 => (g_v A / v_oip3)^2 = 0.10875 => -9.636 dB!
            c3 = (g_v ** 3) / max(v_oip3 ** 2, 1e-12)
            # Softly clamp extreme overdrive past turnover peak so curves don't blow up to infinity
            r_turn = np.sqrt(g_v / max(3.0 * c3, 1e-18))
            r_eff = np.minimum(r, r_turn)
            g_out = g_v * r_eff - c3 * (r_eff ** 3)
            # Smooth AM-PM proportional to drive power normalized to turnover
            phi_out = ampm_max_rad * ((r_eff / max(r_turn, 1e-12)) ** 2)
        elif model_idx == 1:
            # Rapp Solid-State Power Amplifier (SSPA) Model
            v_lin = g_v * r
            g_out = v_lin / ((1.0 + (v_lin / max(v_sat, 1e-12)) ** (2.0 * rapp_p)) ** (1.0 / (2.0 * rapp_p)))
            u = (v_lin / max(v_sat, 1e-12)) ** 2
            phi_out = ampm_max_rad * (u / (1.0 + u))
        else:
            # Saleh Behavioral Model normalized so small-signal gain = g_v and peak output = v_sat
            # g(r) = (g_v * r) / (1 + beta_a * r^2), peak at r_sat = 1/sqrt(beta_a) where g_max = g_v / (2*sqrt(beta_a)) = v_sat
            beta_a = (g_v / max(2.0 * v_sat, 1e-12)) ** 2
            g_out = (g_v * r) / (1.0 + beta_a * (r ** 2))
            phi_out = (2.0 * ampm_max_rad) * (beta_a * (r ** 2)) / (1.0 + beta_a * (r ** 2))

        return g_out * np.exp(1j * (ang + phi_out))

    def measure_two_tone_fft(self, pin_dbm, model_idx, g_v, v_sat, v_oip3, rapp_p, ampm_max_deg, z0=50.0):
        # Coherent complex baseband FFT: N=2048 samples, tones at bins +k0 and -k0 (k0=16)
        N = 2048
        k0 = 16
        n = np.arange(N)
        p_tone_w = 10.0 ** ((pin_dbm - 30.0) / 10.0)
        a_tone = np.sqrt(2.0 * z0 * p_tone_w)
        x_env = a_tone * (np.exp(-1j * 2.0 * np.pi * k0 * n / N) + np.exp(1j * 2.0 * np.pi * k0 * n / N))

        y_env = self.apply_behavioral_nl(x_env, model_idx, g_v, v_sat, v_oip3, rapp_p, ampm_max_deg)
        Y = np.fft.fft(y_env) / N
        P_bins_w = (np.abs(Y) ** 2) / (2.0 * z0)
        P_bins_dbm = 10.0 * np.log10(np.maximum(P_bins_w * 1000.0, 1e-22))

        p_fund = 0.5 * (P_bins_dbm[k0] + P_bins_dbm[N - k0])
        p_im3 = 0.5 * (P_bins_dbm[3 * k0] + P_bins_dbm[N - 3 * k0])
        p_im5 = 0.5 * (P_bins_dbm[5 * k0] + P_bins_dbm[N - 5 * k0])
        return p_fund, p_im3, p_im5, P_bins_dbm, N, k0

    def update_nonlinear_imd_analysis(self):
        z0 = 50.0
        model_idx = self.cmb_nl_model.currentIndex()
        model_name = self.cmb_nl_model.currentText()
        g0_db = self.sp_nl_gain.value()
        oip3_tgt_dbm = self.sp_nl_oip3.value()
        psat_dbm = self.sp_nl_psat.value()
        rapp_p = self.sp_nl_rapp_p.value()
        ampm_max = self.sp_nl_ampm.value()
        pin_op_dbm = self.sp_nl_pin.value()
        df_mhz = self.sp_nl_df.value()
        noise_flr_dbm = self.sp_nl_nf_flr.value()

        g_v = 10.0 ** (g0_db / 20.0)
        v_sat = np.sqrt(2.0 * z0 * (10.0 ** ((psat_dbm - 30.0) / 10.0)))
        v_oip3 = np.sqrt(2.0 * z0 * (10.0 ** ((oip3_tgt_dbm - 30.0) / 10.0)))

        # 1. Single-tone AM-AM & AM-PM sweep to find exact IP1dB / OP1dB
        pin_1t = np.linspace(-40.0, 35.0, 301)
        a_1t = np.sqrt(2.0 * z0 * (10.0 ** ((pin_1t - 30.0) / 10.0)))
        y_1t = self.apply_behavioral_nl(a_1t.astype(complex), model_idx, g_v, v_sat, v_oip3, rapp_p, ampm_max)
        pout_1t_dbm = 10.0 * np.log10(np.maximum(((np.abs(y_1t) ** 2) / (2.0 * z0)) * 1000.0, 1e-22))
        gain_1t_db = pout_1t_dbm - pin_1t
        phase_1t_deg = np.rad2deg(np.angle(y_1t))

        comp_idx = np.where(gain_1t_db <= (g0_db - 1.0))[0]
        if len(comp_idx) > 0:
            j=int(comp_idx[0])
            def comp_err(pin):
                av=np.sqrt(2*z0*10**((pin-30)/10))
                y=self.apply_behavioral_nl(np.array([complex(av)]),model_idx,g_v,v_sat,v_oip3,rapp_p,ampm_max)[0]
                return 10*np.log10(abs(y)**2/(2*z0)*1000)-pin-g0_db+1
            if j==0:
                ip1db=op1db=float('nan')
            else:
                ip1db=brentq(comp_err,pin_1t[j-1],pin_1t[j])
                op1db=ip1db+g0_db-1
        else:
            ip1db = float('nan')
            op1db = float('nan')

        # 2. Two-tone operating point FFT
        p_fund_op, p_im3_op, p_im5_op, P_bins_dbm, N_fft, k0 = self.measure_two_tone_fft(
            pin_op_dbm, model_idx, g_v, v_sat, v_oip3, rapp_p, ampm_max, z0
        )
        ci3_op_dbc = p_fund_op - p_im3_op
        ci5_op_dbc = p_fund_op - p_im5_op

        # Verify order from measured slopes, never force a 3:1 asymptote on Rapp p=2, AMPM=0.
        probe_center=ip1db if np.isfinite(ip1db) else pin_op_dbm
        probes=np.linspace(probe_center-35,probe_center-25,7)
        measurements=np.array([self.measure_two_tone_fft(p,model_idx,g_v,v_sat,v_oip3,rapp_p,ampm_max,z0)[:2] for p in probes])
        mfund,bfund=np.polyfit(probes,measurements[:,0],1)
        mimd,bimd=np.polyfit(probes,measurements[:,1],1)
        intercepts=measurements[:,0]+.5*(measurements[:,0]-measurements[:,1])
        ip3_valid=abs(mfund-1)<.05 and abs(mimd-3)<.15 and np.ptp(intercepts)<.75 and np.min(measurements[:,1])>-195
        oip3_eff=float(np.mean(intercepts)) if ip3_valid else float('nan')
        iip3_eff=oip3_eff-g0_db
        sfdr_db=(2/3)*(oip3_eff-noise_flr_dbm) if ip3_valid else float('nan')
        display_iip3=iip3_eff if ip3_valid else probe_center+15
        display_oip3=oip3_eff if ip3_valid else display_iip3+g0_db
        ip3_note=("Cubic slopes validated; AMPM contributes to measured intercept." if ip3_valid else
                  f"OIP3/SFDR unavailable: fitted fund/IM3-frequency slopes={mfund:.3f}/{mimd:.3f}; requires 1/3 and resolved FFT.")

        # 3. Two-tone power sweep for Intercept Plot & C/I3 vs Pin
        pin_min_sw = min(pin_op_dbm - 20.0, display_iip3 - 40.0)
        pin_max_sw = max(pin_op_dbm + 12.0, (ip1db + 10.0) if not np.isnan(ip1db) else (pin_op_dbm + 15.0))
        pin_sw = np.linspace(pin_min_sw, pin_max_sw, 55)
        pf_sw, im3_sw, im5_sw = [], [], []
        for p_i in pin_sw:
            pf_i, p3_i, p5_i, _, _, _ = self.measure_two_tone_fft(
                p_i, model_idx, g_v, v_sat, v_oip3, rapp_p, ampm_max, z0
            )
            pf_sw.append(pf_i)
            im3_sw.append(p3_i)
            im5_sw.append(p5_i)
        pf_sw = np.array(pf_sw)
        im3_sw = np.array(im3_sw)
        im5_sw = np.array(im5_sw)
        ci3_sw = pf_sw - im3_sw

        # Asymptote lines intersecting at (iip3_eff, oip3_eff)
        pin_asym = np.linspace(pin_min_sw, max(pin_max_sw, display_iip3 + 5.0), 80)
        fund_asym = pin_asym + g0_db
        im3_asym = 3.0 * (pin_asym - iip3_eff) + oip3_eff if ip3_valid else np.full_like(pin_asym,np.nan)

        # --- Plot 1: Two-Tone Output Spectrum ---
        self.plt_nl_spec.clear()
        # Display bins around DC from -6*k0 to +6*k0
        half_span = 6 * k0
        bins_rel = np.arange(-half_span, half_span + 1)
        freq_off_mhz = bins_rel * (df_mhz / (2.0 * k0))
        spec_vals = np.array([P_bins_dbm[b % N_fft] for b in bins_rel])
        spec_disp = np.maximum(spec_vals, noise_flr_dbm)

        self.plt_nl_spec.plot(freq_off_mhz, spec_disp, pen=pg.mkPen('#4c566a', width=1.5))
        # Highlight key spectral tones as stems
        tone_markers = [
            (-0.5 * df_mhz, P_bins_dbm[N_fft - k0], '#51cf66'),
            (+0.5 * df_mhz, P_bins_dbm[k0], '#51cf66'),
            (-1.5 * df_mhz, P_bins_dbm[N_fft - 3 * k0], '#ff6b6b'),
            (+1.5 * df_mhz, P_bins_dbm[3 * k0], '#ff6b6b'),
            (-2.5 * df_mhz, P_bins_dbm[N_fft - 5 * k0], '#fcc419'),
            (+2.5 * df_mhz, P_bins_dbm[5 * k0], '#fcc419'),
        ]
        for f_t, p_t, col in tone_markers:
            p_cl = max(p_t, noise_flr_dbm)
            self.plt_nl_spec.plot([f_t, f_t], [noise_flr_dbm, p_cl], pen=pg.mkPen(col, width=2.8))
            self.plt_nl_spec.plot([f_t], [p_cl], pen=None, symbol='o', symbolSize=8, symbolBrush=col)
        self.plt_nl_spec.setYRange(noise_flr_dbm - 5.0, max(p_fund_op + 10.0, 10.0))

        # --- Plot 2: Intercept Point Plot ---
        self.plt_nl_ip3.clear()
        self.plt_nl_ip3.plot(pin_sw, pf_sw, pen=pg.mkPen('#51cf66', width=2.5), name="Fundamental (1:1)")
        self.plt_nl_ip3.plot(pin_sw, im3_sw, pen=pg.mkPen('#ff6b6b', width=2.5), name="IM3-frequency product (fitted slope shown in report)")
        self.plt_nl_ip3.plot(pin_sw, im5_sw, pen=pg.mkPen('#fcc419', width=1.8), name="IM5-frequency product")
        self.plt_nl_ip3.plot(pin_asym, fund_asym, pen=pg.mkPen('#51cf66', width=1.2, style=Qt.PenStyle.DashLine))
        self.plt_nl_ip3.plot(pin_asym, im3_asym, pen=pg.mkPen('#ff6b6b', width=1.2, style=Qt.PenStyle.DashLine))
        if ip3_valid:
            self.plt_nl_ip3.plot([iip3_eff], [oip3_eff], pen=None, symbol='star', symbolSize=14, symbolBrush='#e5e9f0', name=f"IP3 ({oip3_eff:.1f} dBm)")
        self.plt_nl_ip3.addLine(x=pin_op_dbm, pen=pg.mkPen('#339af0', width=1.2, style=Qt.PenStyle.DotLine))
        self.plt_nl_ip3.setYRange(max(noise_flr_dbm, display_oip3 - 95.0), display_oip3 + 10.0)

        # --- Plot 3: AM-AM & Gain Compression ---
        self.plt_nl_amam.clear()
        self.plt_nl_amam.plot(pin_1t, pout_1t_dbm, pen=pg.mkPen('#51cf66', width=2.5), name="Output Power Pout (dBm)")
        self.plt_nl_amam.plot(pin_1t, gain_1t_db, pen=pg.mkPen('#339af0', width=2.2), name="Instantaneous Gain (dB)")
        if not np.isnan(ip1db):
            self.plt_nl_amam.plot([ip1db], [op1db], pen=None, symbol='o', symbolSize=10, symbolBrush='#ff6b6b', name=f"OP1dB ({op1db:.1f} dBm)")
            self.plt_nl_amam.addLine(x=ip1db, pen=pg.mkPen('#ff6b6b', width=1.1, style=Qt.PenStyle.DashLine))

        # --- Plot 4: AM-PM & C/I3 ---
        self.plt_nl_ampm.clear()
        self.plt_nl_ampm.plot(pin_1t, phase_1t_deg, pen=pg.mkPen('#cc5de8', width=2.5), name="AM-PM Phase Shift (deg)")
        self.plt_nl_ampm.plot(pin_sw, np.clip(ci3_sw, 0.0, 120.0), pen=pg.mkPen('#fcc419', width=2.2, style=Qt.PenStyle.DashLine), name="Two-Tone C/I3 (dBc)")
        self.plt_nl_ampm.addLine(x=pin_op_dbm, pen=pg.mkPen('#339af0', width=1.2, style=Qt.PenStyle.DotLine))

        # Readout Summary
        ratio_str = f"{(iip3_eff - ip1db):.2f} dB" if ip3_valid and np.isfinite(ip1db) else "N/A"
        p1db_str = f"IP1dB = {ip1db:.2f} dBm  /  OP1dB = {op1db:.2f} dBm" if not np.isnan(ip1db) else "Not reached in sweep"
        self.txt_nl_readout.setText(
            f"=== NONLINEAR TWO-TONE SUMMARY ({model_name.split('(')[0].strip()}) ===\n"
            f"Operating Pin    : {pin_op_dbm:.2f} dBm / tone (Total: {pin_op_dbm+3.01:.2f} dBm)\n"
            f"Fund Pout / Tone : {p_fund_op:.2f} dBm  (Gain: {p_fund_op - pin_op_dbm:.2f} dB)\n"
            f"IM3 / IM5 Level  : {p_im3_op:.2f} dBm  /  {p_im5_op:.2f} dBm\n"
            f"C/I3 / C/I5      : {ci3_op_dbc:.2f} dBc  /  {ci5_op_dbc:.2f} dBc\n"
            + (f"Extracted IIP3   : {iip3_eff:.2f} dBm  | OIP3={oip3_eff:.2f} dBm\n" if ip3_valid else "IIP3 / OIP3: N/A for evaluated model slopes\n")
            + f"{ip3_note}\n"
            + f""
            f"1-dB Compression : {p1db_str}\n"
            f"IIP3 - IP1dB Gap : {ratio_str}  (Ideal Cubic = 9.64 dB; OIP3-OP1dB = 10.64 dB)\n"
            f"Cubic SFDR       : {format(sfdr_db,'.2f') if ip3_valid else 'N/A'} dB (vs {noise_flr_dbm:.0f} dBm integrated floor)\n"
            f"Memoryless model; tone spacing does not change distortion. Cubic has added overdrive limiter. Target OIP3 is AM-AM-only before AM-PM."
        )

    # =========================================================================
    # TAB 16: DISTRIBUTED MATCHING & MICROWAVE COUPLERS (POZAR CH. 5 & 7)
    # =========================================================================
    def init_tab_dist_couplers(self):
        tab = QWidget()
        layout = QHBoxLayout(tab)
        splitter = QSplitter(Qt.Orientation.Horizontal)
        layout.addWidget(splitter)

        ctrl = QWidget()
        cl = QVBoxLayout(ctrl)

        # --- Structure Selector & Common Substrate Parameters ---
        mode_grp = QGroupBox("Distributed Structure & Substrate Parameters")
        ml = QGridLayout(mode_grp)

        self.cmb_dc_mode = QComboBox()
        self.cmb_dc_mode.addItems([
            "1. Single-Stub Shunt Matching (Open / Short)",
            "2. Multi-Section λ/4 Transformer (Binomial / Chebyshev)",
            "3. Wilkinson Power Divider (2-Way Equal / Unequal)",
            "4. 90° Branch-Line (Quadrature) Hybrid Coupler",
            "5. 180° Rat-Race (Ring) Hybrid Coupler"
        ])
        self.cmb_dc_mode.currentIndexChanged.connect(self.update_dist_couplers_analysis)

        self.sp_dc_f0 = self.make_dspin(2450.0, 10.0, 100000.0, 50.0, " MHz (Design f0)")
        self.sp_dc_z0 = self.make_dspin(50.0, 5.0, 300.0, 1.0, " Ω (System Z0)")
        self.sp_dc_eeff = self.make_dspin(2.75, 1.0, 50.0, 0.05, " (Eff. ε_eff)", decimals=3)

        btn_sync_sub = QPushButton("Sync ε_eff & f0 from Tab 3 (Substrates)")
        btn_sync_sub.clicked.connect(self.sync_dc_from_tab3)

        ml.addWidget(QLabel("Structure Type:"), 0, 0)
        ml.addWidget(self.cmb_dc_mode, 0, 1)
        ml.addWidget(QLabel("Design Freq (f0):"), 1, 0)
        ml.addWidget(self.sp_dc_f0, 1, 1)
        ml.addWidget(QLabel("Reference Z0:"), 2, 0)
        ml.addWidget(self.sp_dc_z0, 2, 1)
        ml.addWidget(QLabel("Substrate ε_eff:"), 3, 0)
        ml.addWidget(self.sp_dc_eeff, 3, 1)
        ml.addWidget(btn_sync_sub, 4, 0, 1, 2)
        cl.addWidget(mode_grp)

        # --- Matching-Specific Inputs ---
        mat_grp = QGroupBox("Matching Network Inputs (Stub & λ/4 Transformer)")
        gl = QGridLayout(mat_grp)

        self.sp_dc_rl = self.make_dspin(150.0, 1.0, 5000.0, 5.0, " Ω (Load RL)")
        self.sp_dc_xl = self.make_dspin(-60.0, -2000.0, 2000.0, 5.0, " Ω (Load XL)")
        self.cmb_dc_stub = QComboBox()
        self.cmb_dc_stub.addItems(["Open-Circuit Shunt Stub", "Short-Circuit Shunt Stub"])
        self.cmb_dc_sol = QComboBox()
        self.cmb_dc_sol.addItems(["Solution 1 (Shorter d)", "Solution 2 (Alternate d)"])
        self.cmb_dc_xfmr = QComboBox()
        self.cmb_dc_xfmr.addItems(["Binomial (Maximally Flat)", "Chebyshev (Equal-Ripple)"])
        self.sp_dc_nsec = self.make_spin(3, 1, 6, 1)
        self.sp_dc_gmax = self.make_dspin(0.05, 0.005, 0.40, 0.01, " (Cheb. |Γm|)", decimals=3)

        mat_fields = [
            ("Load Resistance RL:", self.sp_dc_rl),
            ("Load Reactance XL:", self.sp_dc_xl),
            ("Stub Termination:", self.cmb_dc_stub),
            ("Stub Branch:", self.cmb_dc_sol),
            ("λ/4 Synthesis Type:", self.cmb_dc_xfmr),
            ("λ/4 Sections (N):", self.sp_dc_nsec),
            ("Chebyshev Max |Γm|:", self.sp_dc_gmax),
        ]
        for idx, (lbl, w) in enumerate(mat_fields):
            gl.addWidget(QLabel(lbl), idx, 0)
            gl.addWidget(w, idx, 1)
            if hasattr(w, 'valueChanged'):
                w.valueChanged.connect(self.update_dist_couplers_analysis)
            elif hasattr(w, 'currentIndexChanged'):
                w.currentIndexChanged.connect(self.update_dist_couplers_analysis)
        cl.addWidget(mat_grp)

        # --- Coupler / Divider Inputs ---
        cpl_grp = QGroupBox("Coupler / Divider Split Parameters")
        pl_c = QGridLayout(cpl_grp)
        self.sp_dc_split_db = self.make_dspin(0.0, -10.0, 10.0, 0.5, " dB (Wilkinson P3/P2)")
        self.sp_dc_coup_db = self.make_dspin(3.01, 2.0, 12.0, 0.5, " dB (Branch-Line C)")
        pl_c.addWidget(QLabel("Wilkinson Split Ratio:"), 0, 0)
        pl_c.addWidget(self.sp_dc_split_db, 0, 1)
        pl_c.addWidget(QLabel("Branch-Line Coupling:"), 1, 0)
        pl_c.addWidget(self.sp_dc_coup_db, 1, 1)
        cl.addWidget(cpl_grp)

        for w in (self.sp_dc_f0, self.sp_dc_z0, self.sp_dc_eeff, self.sp_dc_split_db, self.sp_dc_coup_db):
            w.valueChanged.connect(self.update_dist_couplers_analysis)

        self.txt_dc_readout = QTextEdit()
        self.txt_dc_readout.setReadOnly(True)
        cl.addWidget(self.txt_dc_readout)

        # Right side: 3 Plots (Broadband S-Params Mag, Phase/VSWR, Smith Chart / Z-Profile)
        plt_w = QWidget()
        pl = QGridLayout(plt_w)

        self.plt_dc_mag = pg.PlotWidget(title="Broadband S-Parameters Magnitude (dB)")
        self.plt_dc_mag.setLabel('bottom', 'Frequency', units='MHz')
        self.plt_dc_mag.setLabel('left', 'Magnitude', units='dB')
        self.plt_dc_mag.showGrid(x=True, y=True, alpha=0.3)
        self.plt_dc_mag.addLegend()

        self.plt_dc_aux = pg.PlotWidget(title="Phase Balance (deg) / VSWR")
        self.plt_dc_aux.setLabel('bottom', 'Frequency', units='MHz')
        self.plt_dc_aux.setLabel('left', 'Value')
        self.plt_dc_aux.showGrid(x=True, y=True, alpha=0.3)
        self.plt_dc_aux.addLegend()

        self.plt_dc_geom = pg.PlotWidget(title="Smith Chart / Section Impedance Profile")
        self.plt_dc_geom.showGrid(x=True, y=True, alpha=0.3)

        pl.addWidget(self.plt_dc_mag, 0, 0, 1, 2)
        pl.addWidget(self.plt_dc_aux, 1, 0)
        pl.addWidget(self.plt_dc_geom, 1, 1)

        splitter.addWidget(ctrl)
        splitter.addWidget(plt_w)
        splitter.setSizes([420, 1100])

        self.tabs.addTab(tab, "16. Dist. Match & Couplers")
        self.update_dist_couplers_analysis()

    def sync_dc_from_tab3(self):
        w = self.sp_tl_w.value()
        h = self.sp_tl_h.value()
        t = self.sp_tl_t.value()
        s = self.sp_tl_gap.value()
        er = self.sp_tl_er.value()
        tand = self.sp_tl_tand.value()
        sigma = self.sp_tl_sigma.value()
        f = self.sp_tl_freq.value()
        mode = self.cmb_tl_type.currentText()
        _, e_eff, _, _, _, _ = self.compute_tline_metrics(w, h, t, s, er, tand, sigma, f, mode)
        self.sp_dc_eeff.blockSignals(True)
        self.sp_dc_f0.blockSignals(True)
        self.sp_dc_eeff.setValue(float(e_eff))
        self.sp_dc_f0.setValue(float(f))
        self.sp_dc_eeff.blockSignals(False)
        self.sp_dc_f0.blockSignals(False)
        self.update_dist_couplers_analysis()

    def _add_tline_y_branch(self, Y, i, j, zc, theta):
        """Stamp a lossless transmission line of impedance zc and electrical length theta (rad) into nodal Y matrix."""
        sin_t = np.sin(theta)
        cos_t = np.cos(theta)
        if abs(sin_t) < 1e-9:
            sin_t = 1e-9 if sin_t >= 0 else -1e-9
        y11 = -1j * (cos_t / sin_t) / zc
        y12 = 1j / (zc * sin_t)
        Y[i, i] += y11
        Y[j, j] += y11
        Y[i, j] += y12
        Y[j, i] += y12

    def _y_to_s_nport(self, Y, z0):
        n = Y.shape[0]
        I = np.eye(n, dtype=complex)
        return np.linalg.solve((I+z0*Y).T,(I-z0*Y).T).T

    def _design_chebyshev_xfmr(self, z0, rl, n_sec, gamma_m):
        """Small-reflection Chebyshev synthesis; verify exact ABCD ripple (not guaranteed)."""
        if n_sec == 1:
            return np.array([np.sqrt(z0 * rl)])
        rho_tot = 0.5 * abs(math.log(rl / z0))
        if rho_tot <= gamma_m:
            sec_tm = 1.0
        else:
            sec_tm = math.cosh(math.acosh(rho_tot / gamma_m) / n_sec)

        # Evaluate T_N(sec_tm * cos(theta)) via discrete cosine series to get exact symmetric weights
        M = 2048
        th = np.linspace(0.0, 2.0 * np.pi, M, endpoint=False)
        x = sec_tm * np.cos(th)
        # Evaluate Chebyshev polynomial T_N(x)
        T_vals = np.where(
            np.abs(x) <= 1.0,
            np.cos(n_sec * np.arccos(np.clip(x, -1.0, 1.0))),
            np.cosh(n_sec * np.arccosh(np.maximum(np.abs(x), 1.0))) * np.where((x < 0) & (n_sec % 2 == 1), -1.0, 1.0)
        )
        # Extract Fourier cosine coefficients a_k of cos((n_sec - 2k)*theta)
        # T_N(sec_tm * cos(th)) = sum_{k=0}^{n_sec} w_k * exp(j*(n_sec - 2k)*th)
        fft_c = np.fft.fft(T_vals) / M
        gammas = np.zeros(n_sec + 1)
        for k in range(n_sec + 1):
            harm = n_sec - 2 * k
            gammas[k] = np.real(fft_c[harm % M])
        # Scale so sum(gammas) = 0.5 * ln(rl / z0)
        sign_dir = 1.0 if rl >= z0 else -1.0
        scale = (0.5 * math.log(rl / z0)) / max(np.sum(gammas), 1e-12)
        if np.sum(gammas) < 0:
            scale = (0.5 * math.log(rl / z0)) / np.sum(gammas)
        gammas = gammas * scale

        z_secs = np.zeros(n_sec)
        ln_z = math.log(z0)
        for k in range(n_sec):
            ln_z += 2.0 * gammas[k]
            z_secs[k] = math.exp(ln_z)
        return z_secs

    def update_dist_couplers_analysis(self):
        c0 = 299792458.0
        mode_idx = self.cmb_dc_mode.currentIndex()
        f0_mhz = self.sp_dc_f0.value()
        z0 = self.sp_dc_z0.value()
        e_eff = self.sp_dc_eeff.value()
        lam_g_mm = (c0 / (f0_mhz * 1e6 * np.sqrt(e_eff))) * 1e3
        eps = 1e-12

        self.plt_dc_mag.clear()
        self.plt_dc_aux.clear()
        self.plt_dc_geom.clear()
        self.plt_dc_geom.setAspectLocked(False)
        self.plt_dc_geom.showAxis('bottom')
        self.plt_dc_geom.showAxis('left')

        # ---------------------------------------------------------------------
        # MODE 1: SINGLE-STUB SHUNT MATCHING
        # ---------------------------------------------------------------------
        if mode_idx == 0:
            rl = self.sp_dc_rl.value()
            xl = self.sp_dc_xl.value()
            is_open = (self.cmb_dc_stub.currentIndex() == 0)
            sol_idx = self.cmb_dc_sol.currentIndex()

            # Exact Pozar Eq. (5.11)-(5.16)
            if abs(rl - z0) < 1e-9:
                t_list = [-xl/(2*z0), float("inf")] if abs(xl)>1e-12 else [0.]
            else:
                rad = math.sqrt(max(rl * ((z0 - rl) ** 2 + xl ** 2) / z0, 0.0))
                t1 = (xl + rad) / (rl - z0)
                t2 = (xl - rad) / (rl - z0)
                t_list = [t1, t2]

            # Convert t to d/lambda in [0, 0.5) and sort so Solution 1 is shorter distance d
            sols = []
            for t in t_list:
                d_lam = math.atan(t) / (2.0 * math.pi)
                if d_lam < 0.0:
                    d_lam += 0.5
                if np.isinf(t):
                    B=xl/z0**2
                else:
                    B = (rl ** 2 * t - (z0 - xl * t) * (xl + z0 * t)) / (z0 * (rl ** 2 + (xl + z0 * t) ** 2))
                if is_open:
                    l_lam=math.atan(-B*z0)/(2*math.pi)
                else:
                    l_lam=math.atan(1/(B*z0))/(2*math.pi) if abs(B*z0)>1e-14 else .25
                if l_lam < 0.0:
                    l_lam += 0.5
                sols.append((d_lam, l_lam, B))
            sols.sort(key=lambda x: x[0])
            d_lam, l_lam, B_val = sols[min(sol_idx, len(sols) - 1)]

            d_mm = d_lam * lam_g_mm
            l_mm = l_lam * lam_g_mm

            # Broadband sweep 0.2*f0 to 2.0*f0
            freqs = np.unique(np.r_[np.linspace(f0_mhz * 0.2, f0_mhz * 2.0, 400), f0_mhz])
            f_ratio = freqs / f0_mhz
            zL = rl + 1j * xl
            bd = 2.0 * np.pi * d_lam * f_ratio
            bl = 2.0 * np.pi * l_lam * f_ratio

            # Impedance after line section d
            z_after_d = z0 * (zL + 1j * z0 * np.tan(bd)) / (z0 + 1j * zL * np.tan(bd))
            y_after_d = 1.0 / z_after_d
            # Stub admittance
            if is_open:
                y_stub = 1j * np.tan(bl) / z0
            else:
                y_stub = -1j / (z0 * np.where(np.abs(np.tan(bl)) < 1e-9, 1e-9, np.tan(bl)))
            y_in = y_after_d + y_stub
            z_in = 1.0 / y_in
            gamma_in = (z_in - z0) / (z_in + z0)
            s11_db = 20.0 * np.log10(np.maximum(np.abs(gamma_in), eps))
            s21_db = 10.0 * np.log10(np.maximum(1.0 - np.abs(gamma_in) ** 2, eps))
            vswr = (1.0 + np.minimum(np.abs(gamma_in), 0.995)) / (1.0 - np.minimum(np.abs(gamma_in), 0.995))

            # Estimate 10 dB return loss bandwidth
            bw_mask = s11_db <= -10.0
            f_in_bw = freqs[bw_mask]
            # Contiguous band around f0
            idx0 = int(np.argmin(np.abs(freqs - f0_mhz)))
            bw_pct = 0.0
            if bw_mask[idx0]:
                i_lo = idx0
                while i_lo > 0 and bw_mask[i_lo - 1]:
                    i_lo -= 1
                i_hi = idx0
                while i_hi < len(freqs) - 1 and bw_mask[i_hi + 1]:
                    i_hi += 1
                bw_pct = 100.0 * (freqs[i_hi] - freqs[i_lo]) / f0_mhz

            self.plt_dc_mag.setTitle("Single-Stub Match: S11 & Delivered-Power Ratio into Specified Load")
            self.plt_dc_mag.plot(freqs, s11_db, pen=pg.mkPen('#ff6b6b', width=2.5), name="|S11| (dB)")
            self.plt_dc_mag.plot(freqs, s21_db, pen=pg.mkPen('#51cf66', width=2.0), name="Delivered power into specified load (dB)")
            self.plt_dc_mag.addLine(x=f0_mhz, pen=pg.mkPen('#e5e9f0', width=1, style=Qt.PenStyle.DashLine))
            self.plt_dc_mag.addLine(y=-10.0, pen=pg.mkPen('#fcc419', width=1, style=Qt.PenStyle.DotLine))
            self.plt_dc_mag.setYRange(-45.0, 2.0)

            self.plt_dc_aux.setTitle("Input VSWR vs Frequency")
            self.plt_dc_aux.setLabel('left', 'VSWR')
            self.plt_dc_aux.plot(freqs, np.clip(vswr, 1.0, 15.0), pen=pg.mkPen('#339af0', width=2.5), name="VSWR")
            self.plt_dc_aux.addLine(y=2.0, pen=pg.mkPen('#fcc419', width=1, style=Qt.PenStyle.DashLine))
            self.plt_dc_aux.addLine(x=f0_mhz, pen=pg.mkPen('#e5e9f0', width=1, style=Qt.PenStyle.DashLine))

            # Smith Chart Trajectory
            self.plt_dc_geom.setTitle("Smith Chart: Load ΓL -> Line d -> Stub l -> Center")
            self.plt_dc_geom.setAspectLocked(True)
            self.plt_dc_geom.setXRange(-1.15, 1.15)
            self.plt_dc_geom.setYRange(-1.15, 1.15)
            self.plt_dc_geom.hideAxis('bottom')
            self.plt_dc_geom.hideAxis('left')
            self.draw_smith_grid(self.plt_dc_geom)
            # Arc along series line d at f0
            d_arc = np.linspace(0.0, 2.0 * np.pi * d_lam, 80)
            z_arc = z0 * (zL + 1j * z0 * np.tan(d_arc)) / (z0 + 1j * zL * np.tan(d_arc))
            g_arc = (z_arc - z0) / (z_arc + z0)
            self.plt_dc_geom.plot(np.real(g_arc), np.imag(g_arc), pen=pg.mkPen('#339af0', width=2.5))
            # Arc along stub susceptance addition
            b_arc = np.linspace(0.0, -B_val, 60)
            y_end = 1.0 / z_arc[-1] + 1j * b_arc
            g_stub_arc = (1.0 / y_end - z0) / (1.0 / y_end + z0)
            self.plt_dc_geom.plot(np.real(g_stub_arc), np.imag(g_stub_arc), pen=pg.mkPen('#51cf66', width=2.5))
            self.plt_dc_geom.plot([np.real(g_arc[0])], [np.imag(g_arc[0])], pen=None, symbol='o', symbolSize=9, symbolBrush='#ff6b6b')
            self.plt_dc_geom.plot([0.0], [0.0], pen=None, symbol='star', symbolSize=12, symbolBrush='#51cf66')

            self.txt_dc_readout.setText(
                f"=== SINGLE-STUB SHUNT MATCH @ {f0_mhz:.1f} MHz ===\n"
                f"Load Impedance ZL : {rl:.2f} {'+' if xl>=0 else '-'} j{abs(xl):.2f} Ω\n"
                f"Guide Wavelength  : λg = {lam_g_mm:.2f} mm (ε_eff={e_eff:.3f})\n"
                f"Stub Termination  : {'Open-Circuit' if is_open else 'Short-Circuit'} (Sol #{sol_idx+1})\n"
                f"Distance d (Load) : {d_lam:.4f} λ  ({d_lam*360:.1f}°)  = {d_mm:.2f} mm\n"
                f"Stub Length l     : {l_lam:.4f} λ  ({l_lam*360:.1f}°)  = {l_mm:.2f} mm\n"
                f"Stub Susceptance  : {-B_val*1e3:+.3f} mS\n"
                f"10 dB RL Bandwidth: {bw_pct:.1f}% around {f0_mhz:.1f} MHz\nIdeal nondispersive lines and constant complex load. No junction or loss model."
            )

        # ---------------------------------------------------------------------
        # MODE 2: MULTI-SECTION QUARTER-WAVE TRANSFORMER (BINOMIAL / CHEBYSHEV)
        # ---------------------------------------------------------------------
        elif mode_idx == 1:
            rl = self.sp_dc_rl.value()
            n_sec = self.sp_dc_nsec.value()
            is_cheb = (self.cmb_dc_xfmr.currentIndex() == 1)
            gamma_m = self.sp_dc_gmax.value()

            if not is_cheb:
                # Binomial (Maximally Flat) exact Pozar Eq. (5.52)
                z_secs = np.zeros(n_sec)
                ln_z = math.log(z0)
                ratio_ln = math.log(rl / z0)
                for k in range(n_sec):
                    cn = math.comb(n_sec, k)
                    ln_z += (2.0 ** (-n_sec)) * cn * ratio_ln
                    z_secs[k] = math.exp(ln_z)
                synth_lbl = "Binomial (small-reflection synthesis)"
            else:
                z_secs = self._design_chebyshev_xfmr(z0, rl, n_sec, gamma_m)
                synth_lbl = f"Chebyshev initial synthesis (target |Gamma_m|={gamma_m:.3f}, NOT guaranteed)"

            # Exact ABCD cascade over 0.1*f0 to 2.0*f0
            freqs = np.unique(np.r_[np.linspace(f0_mhz * 0.1, f0_mhz * 2.0, 500), f0_mhz])
            theta_arr = (np.pi / 2.0) * (freqs / f0_mhz)
            s11_arr = np.zeros(len(freqs), dtype=complex)
            for i, th in enumerate(theta_arr):
                M = np.eye(2, dtype=complex)
                c_t, s_t = math.cos(th), math.sin(th)
                for zn in z_secs:
                    M = M @ np.array([[c_t, 1j * zn * s_t], [1j * s_t / zn, c_t]], dtype=complex)
                z_in = (M[0, 0] * rl + M[0, 1]) / (M[1, 0] * rl + M[1, 1])
                s11_arr[i] = (z_in - z0) / (z_in + z0)

            s11_db = 20.0 * np.log10(np.maximum(np.abs(s11_arr), eps))
            s21_db = 10.0 * np.log10(np.maximum(1.0 - np.abs(s11_arr) ** 2, eps))
            vswr = (1.0 + np.minimum(np.abs(s11_arr), 0.995)) / (1.0 - np.minimum(np.abs(s11_arr), 0.995))
            synthesis_note=""
            if is_cheb:
                rho=.5*abs(np.log(rl/z0))
                tm=np.arccos(1/np.cosh(np.arccosh(rho/gamma_m)/n_sec)) if rho>gamma_m else 0.
                theta_check=np.linspace(tm,np.pi-tm,1001)
                gam_check=[]
                for th in theta_check:
                    mat=np.eye(2,dtype=complex)
                    for zn in z_secs:
                        mat=mat@np.array([[np.cos(th),1j*zn*np.sin(th)],[1j*np.sin(th)/zn,np.cos(th)]])
                    zi=(mat[0,0]*rl+mat[0,1])/(mat[1,0]*rl+mat[1,1])
                    gam_check.append(abs((zi-z0)/(zi+z0)))
                peak_actual=max(gam_check)
                synthesis_note=f"\nVerified ideal-network max |Gamma| in nominal Cheb band={peak_actual:.6f}; target={gamma_m:.6f}. "
                synthesis_note += "TARGET MISSED: optimize impedances / increase section count." if peak_actual>gamma_m*(1+1e-5) else "Target met on 1001-point verification grid."


            idx0 = int(np.argmin(np.abs(freqs - f0_mhz)))
            bw_mask = s11_db <= -15.0
            bw_pct = 0.0
            if bw_mask[idx0]:
                i_lo, i_hi = idx0, idx0
                while i_lo > 0 and bw_mask[i_lo - 1]:
                    i_lo -= 1
                while i_hi < len(freqs) - 1 and bw_mask[i_hi + 1]:
                    i_hi += 1
                bw_pct = 100.0 * (freqs[i_hi] - freqs[i_lo]) / f0_mhz

            self.plt_dc_mag.setTitle(f"{n_sec}-Section {synth_lbl} λ/4 Transformer: S11 & Delivered-Power Ratio (dB)")
            self.plt_dc_mag.plot(freqs, s11_db, pen=pg.mkPen('#ff6b6b', width=2.5), name="|S11| Return Loss (dB)")
            self.plt_dc_mag.plot(freqs, s21_db, pen=pg.mkPen('#51cf66', width=2.0), name="Delivered-power ratio into specified load (dB)")
            self.plt_dc_mag.addLine(x=f0_mhz, pen=pg.mkPen('#e5e9f0', width=1, style=Qt.PenStyle.DashLine))
            self.plt_dc_mag.addLine(y=-15.0, pen=pg.mkPen('#fcc419', width=1, style=Qt.PenStyle.DotLine))
            self.plt_dc_mag.setYRange(-55.0, 2.0)

            self.plt_dc_aux.setTitle("Input VSWR Across Frequency")
            self.plt_dc_aux.setLabel('left', 'VSWR')
            self.plt_dc_aux.plot(freqs, np.clip(vswr, 1.0, 8.0), pen=pg.mkPen('#339af0', width=2.5), name="VSWR")
            self.plt_dc_aux.addLine(x=f0_mhz, pen=pg.mkPen('#e5e9f0', width=1, style=Qt.PenStyle.DashLine))

            # Stepped Impedance Profile Plot
            self.plt_dc_geom.setTitle("Stepped Characteristic Impedance Profile (Z0 -> Z1..ZN -> RL)")
            self.plt_dc_geom.setLabel('bottom', 'Section Index (0=Source, N+1=Load)')
            self.plt_dc_geom.setLabel('left', 'Impedance', units='Ω')
            z_profile = np.concatenate(([z0], z_secs, [rl]))
            x_idx = np.arange(len(z_profile))
            bar = pg.BarGraphItem(x=x_idx, height=z_profile, width=0.6, brush='#339af0', pen='#e5e9f0')
            self.plt_dc_geom.addItem(bar)

            sec_len_mm = 0.25 * lam_g_mm
            z_lines = "\n".join([f"  Section {k+1} (λ/4 = {sec_len_mm:.2f} mm): Z{k+1} = {zn:.2f} Ω" for k, zn in enumerate(z_secs)])
            self.txt_dc_readout.setText(
                f"=== {n_sec}-SECTION {synth_lbl.upper()} λ/4 XFMR ===\n"
                f"Match Z0 -> RL    : {z0:.1f} Ω -> {rl:.1f} Ω @ {f0_mhz:.1f} MHz\n"
                f"Total Length      : {n_sec * sec_len_mm:.2f} mm ({n_sec}*λg/4)\n"
                f"15 dB RL Bandwidth: {bw_pct:.1f}% (exact ideal-line analysis; synthesis approximate)\n"
                f"Per-arm lengths assume common eps_eff; PCB widths/dispersion/junctions require EM validation.\n"
                f"{z_lines}{synthesis_note}"
            )

        # ---------------------------------------------------------------------
        # MODE 3: WILKINSON POWER DIVIDER (2-WAY, EQUAL OR UNEQUAL SPLIT)
        # ---------------------------------------------------------------------
        elif mode_idx == 2:
            split_db = self.sp_dc_split_db.value()
            # K^2 = P3 / P2
            K2 = 10.0 ** (split_db / 10.0)
            K = math.sqrt(K2)
            # Exact Pozar Eq. (7.106a-c)
            z03 = z0 * math.sqrt((1.0 + K2) / (K ** 3))
            z02 = (K2) * z03
            r_iso = z0 * (K + 1.0 / K)
            zm2 = z0 * math.sqrt(K)     # Output matching transformer for Port 2 (if unequal)
            zm3 = z0 / math.sqrt(K)     # Output matching transformer for Port 3 (if unequal)
            # Port impedances at the resistor nodes before output transformers
            r_port2_int = z0 * K
            r_port3_int = z0 / K

            freqs = np.unique(np.r_[np.linspace(f0_mhz * 0.2, f0_mhz * 2.0, 350), f0_mhz])
            s11_arr, s21_arr, s31_arr, s32_arr = [], [], [], []
            for f in freqs:
                th = (np.pi / 2.0) * (f / f0_mhz)
                # 3-port nodal Y matrix (Port 0=Input, Port 1=Out2, Port 2=Out3)
                # For unequal split, include the λ/4 output matching sections (zm2, zm3) via 5-node network -> reduce to 3 ports
                if abs(split_db) < 1e-4:
                    Y = np.zeros((3, 3), dtype=complex)
                    self._add_tline_y_branch(Y, 0, 1, z02, th)
                    self._add_tline_y_branch(Y, 0, 2, z03, th)
                    g_iso = 1.0 / r_iso
                    Y[1, 1] += g_iso
                    Y[2, 2] += g_iso
                    Y[1, 2] -= g_iso
                    Y[2, 1] -= g_iso
                    S = self._y_to_s_nport(Y, z0)
                else:
                    # 5 nodes: 0=In, 1=Out2_ext, 2=Out3_ext, 3=Int2, 4=Int3
                    Y5 = np.zeros((5, 5), dtype=complex)
                    self._add_tline_y_branch(Y5, 0, 3, z02, th)
                    self._add_tline_y_branch(Y5, 0, 4, z03, th)
                    g_iso = 1.0 / r_iso
                    Y5[3, 3] += g_iso
                    Y5[4, 4] += g_iso
                    Y5[3, 4] -= g_iso
                    Y5[4, 3] -= g_iso
                    self._add_tline_y_branch(Y5, 3, 1, zm2, th)
                    self._add_tline_y_branch(Y5, 4, 2, zm3, th)
                    # Schur complement to eliminate internal nodes (3, 4)
                    Y_ee = Y5[:3, :3]
                    Y_ei = Y5[:3, 3:]
                    Y_ie = Y5[3:, :3]
                    Y_ii = Y5[3:, 3:]
                    S=loaded_nodal_s(Y5,z0,3)

                s11_arr.append(S[0, 0])
                s21_arr.append(S[1, 0])
                s31_arr.append(S[2, 0])
                s32_arr.append(S[2, 1])

            s11_arr = np.array(s11_arr)
            s21_arr = np.array(s21_arr)
            s31_arr = np.array(s31_arr)
            s32_arr = np.array(s32_arr)

            s11_db = 20.0 * np.log10(np.maximum(np.abs(s11_arr), eps))
            s21_db = 20.0 * np.log10(np.maximum(np.abs(s21_arr), eps))
            s31_db = 20.0 * np.log10(np.maximum(np.abs(s31_arr), eps))
            s32_db = 20.0 * np.log10(np.maximum(np.abs(s32_arr), eps))
            ph_diff = np.angle(s21_arr * np.conj(s31_arr), deg=True)

            self.plt_dc_mag.setTitle("Wilkinson Power Divider: Through |S21|, |S31|, Return |S11| & Isolation |S32| (dB)")
            self.plt_dc_mag.plot(freqs, s21_db, pen=pg.mkPen('#51cf66', width=2.5), name="|S21| Port 2 (dB)")
            self.plt_dc_mag.plot(freqs, s31_db, pen=pg.mkPen('#339af0', width=2.2, style=Qt.PenStyle.DashLine), name="|S31| Port 3 (dB)")
            self.plt_dc_mag.plot(freqs, s11_db, pen=pg.mkPen('#ff6b6b', width=2.0), name="|S11| Return Loss (dB)")
            self.plt_dc_mag.plot(freqs, s32_db, pen=pg.mkPen('#fcc419', width=2.0), name="|S32| Isolation (dB)")
            self.plt_dc_mag.addLine(x=f0_mhz, pen=pg.mkPen('#e5e9f0', width=1, style=Qt.PenStyle.DashLine))
            self.plt_dc_mag.setYRange(-50.0, 2.0)

            self.plt_dc_aux.setTitle("Output Phase Difference (∠S21 - ∠S31, deg)")
            self.plt_dc_aux.setLabel('left', 'Phase Diff (deg)')
            self.plt_dc_aux.plot(freqs, ph_diff, pen=pg.mkPen('#cc5de8', width=2.5), name="Phase Balance (deg)")
            self.plt_dc_aux.addLine(y=0.0, pen=pg.mkPen('#51cf66', width=1, style=Qt.PenStyle.DashLine))

            # Impedance Bar Summary
            self.plt_dc_geom.setTitle("Wilkinson Branch Impedances & Isolation Resistor (Ω)")
            self.plt_dc_geom.setLabel('bottom', '0=Z0, 1=Z02, 2=Z03, 3=R_iso')
            self.plt_dc_geom.setLabel('left', 'Impedance / Resistance', units='Ω')
            bar = pg.BarGraphItem(x=[0, 1, 2, 3], height=[z0, z02, z03, r_iso], width=0.55, brush='#51cf66', pen='#e5e9f0')
            self.plt_dc_geom.addItem(bar)

            idx0 = int(np.argmin(np.abs(freqs - f0_mhz)))
            qtr_mm = 0.25 * lam_g_mm
            extra_xfmr = f"Out Match λ/4    : Zm2={zm2:.2f} Ω, Zm3={zm3:.2f} Ω\n" if abs(split_db) >= 1e-4 else ""
            self.txt_dc_readout.setText(
                f"=== WILKINSON POWER DIVIDER @ {f0_mhz:.1f} MHz ===\n"
                f"Power Split P3/P2: {split_db:+.2f} dB (K = {K:.3f})\n"
                f"Quarter-Wave Len : λg/4 = {qtr_mm:.2f} mm (ε_eff={e_eff:.3f})\n"
                f"Arm 2 Impedance  : Z02 = {z02:.2f} Ω\n"
                f"Arm 3 Impedance  : Z03 = {z03:.2f} Ω\n"
                f"Isolation Resist : R_iso = {r_iso:.2f} Ω\n"
                f"{extra_xfmr}"
                f"@ f0 Metrics     : |S21|={s21_db[idx0]:.2f} dB, |S31|={s31_db[idx0]:.2f} dB\n"
                f"Return / Isol.   : |S11|={s11_db[idx0]:.1f} dB, |S32|={s32_db[idx0]:.1f} dB"
            )

        # ---------------------------------------------------------------------
        # MODE 4: 90° BRANCH-LINE (QUADRATURE) HYBRID COUPLER
        # ---------------------------------------------------------------------
        elif mode_idx == 3:
            c_db = self.sp_dc_coup_db.value()
            # Power coupling factor C_lin = P3 / Pin = 10^(-c_db/10); Through T_lin = 1 - C_lin
            c_lin = min(0.95, 10.0 ** (-c_db / 10.0))
            t_lin = max(0.05, 1.0 - c_lin)
            # Exact branch-line design equations: Z_series = Z0 * sqrt(t_lin), Z_shunt = Z0 * sqrt(t_lin / c_lin)
            z_series = z0 * math.sqrt(t_lin)
            z_shunt = z0 * math.sqrt(t_lin / c_lin)

            freqs = np.unique(np.r_[np.linspace(f0_mhz * 0.4, f0_mhz * 1.6, 350), f0_mhz])
            s11_a, s21_a, s31_a, s41_a = [], [], [], []
            for f in freqs:
                th = (np.pi / 2.0) * (f / f0_mhz)
                # 4-port ring: 0=In, 1=Through, 2=Coupled, 3=Isolated
                # Series arms: (0-1) and (3-2); Shunt arms: (0-3) and (1-2)
                Y = np.zeros((4, 4), dtype=complex)
                self._add_tline_y_branch(Y, 0, 1, z_series, th)
                self._add_tline_y_branch(Y, 3, 2, z_series, th)
                self._add_tline_y_branch(Y, 0, 3, z_shunt, th)
                self._add_tline_y_branch(Y, 1, 2, z_shunt, th)
                S = self._y_to_s_nport(Y, z0)
                s11_a.append(S[0, 0])
                s21_a.append(S[1, 0])
                s31_a.append(S[2, 0])
                s41_a.append(S[3, 0])

            s11_a, s21_a, s31_a, s41_a = map(np.array, (s11_a, s21_a, s31_a, s41_a))
            s11_db = 20.0 * np.log10(np.maximum(np.abs(s11_a), eps))
            s21_db = 20.0 * np.log10(np.maximum(np.abs(s21_a), eps))
            s31_db = 20.0 * np.log10(np.maximum(np.abs(s31_a), eps))
            s41_db = 20.0 * np.log10(np.maximum(np.abs(s41_a), eps))
            ph_diff = np.angle(s21_a * np.conj(s31_a), deg=True)

            self.plt_dc_mag.setTitle("90° Branch-Line Hybrid Coupler: |S21| Through, |S31| Coupled, |S11| & |S41| Isolation")
            self.plt_dc_mag.plot(freqs, s21_db, pen=pg.mkPen('#51cf66', width=2.5), name="|S21| Through (dB)")
            self.plt_dc_mag.plot(freqs, s31_db, pen=pg.mkPen('#339af0', width=2.5), name="|S31| Coupled (dB)")
            self.plt_dc_mag.plot(freqs, s11_db, pen=pg.mkPen('#ff6b6b', width=1.8), name="|S11| Return Loss (dB)")
            self.plt_dc_mag.plot(freqs, s41_db, pen=pg.mkPen('#fcc419', width=1.8, style=Qt.PenStyle.DashLine), name="|S41| Isolation (dB)")
            self.plt_dc_mag.addLine(x=f0_mhz, pen=pg.mkPen('#e5e9f0', width=1, style=Qt.PenStyle.DashLine))
            self.plt_dc_mag.setYRange(-50.0, 2.0)

            self.plt_dc_aux.setTitle("Quadrature Phase Difference (∠S21 - ∠S31, Target = 90°)")
            self.plt_dc_aux.setLabel('left', 'Phase Diff (deg)')
            self.plt_dc_aux.plot(freqs, ph_diff, pen=pg.mkPen('#cc5de8', width=2.5), name="∠S21 - ∠S31 (deg)")
            self.plt_dc_aux.addLine(y=90.0, pen=pg.mkPen('#51cf66', width=1.2, style=Qt.PenStyle.DashLine))
            self.plt_dc_aux.addLine(x=f0_mhz, pen=pg.mkPen('#e5e9f0', width=1, style=Qt.PenStyle.DotLine))

            self.plt_dc_geom.setTitle("Branch-Line Arm Impedances (Ω)")
            self.plt_dc_geom.setLabel('bottom', '0=Port Z0, 1=Series Arm, 2=Shunt Arm')
            self.plt_dc_geom.setLabel('left', 'Impedance', units='Ω')
            bar = pg.BarGraphItem(x=[0, 1, 2], height=[z0, z_series, z_shunt], width=0.5, brush='#339af0', pen='#e5e9f0')
            self.plt_dc_geom.addItem(bar)

            idx0 = int(np.argmin(np.abs(freqs - f0_mhz)))
            qtr_mm = 0.25 * lam_g_mm
            self.txt_dc_readout.setText(
                f"=== 90° BRANCH-LINE HYBRID @ {f0_mhz:.1f} MHz ===\n"
                f"Target Coupling  : {c_db:.2f} dB\n"
                f"All Arm Lengths  : λg/4 = {qtr_mm:.2f} mm (ε_eff={e_eff:.3f})\n"
                f"Series Arm Z_ser : {z_series:.2f} Ω (Top & Bottom)\n"
                f"Shunt Arm Z_shu  : {z_shunt:.2f} Ω (Left & Right)\n"
                f"@ f0 Through/Cpl : |S21|={s21_db[idx0]:.2f} dB, |S31|={s31_db[idx0]:.2f} dB\n"
                f"@ f0 Phase Diff  : {ph_diff[idx0]:.2f}° (Ideal = 90.00°)\n"
                f"Return / Isol.   : |S11|={s11_db[idx0]:.1f} dB, |S41|={s41_db[idx0]:.1f} dB"
            )

        # ---------------------------------------------------------------------
        # MODE 5: 180° RAT-RACE (RING) HYBRID COUPLER
        # ---------------------------------------------------------------------
        else:
            z_ring = z0 * math.sqrt(2.0)
            freqs = np.unique(np.r_[np.linspace(f0_mhz * 0.4, f0_mhz * 1.6, 350), f0_mhz])
            s11_a, s21_a, s31_a, s41_a = [], [], [], []
            s24_a, s34_a = [], []
            for f in freqs:
                th = (np.pi / 2.0) * (f / f0_mhz)
                # 4-port ring: 0=Sum(Σ), 1=Port2, 2=Port3, 3=Diff(Δ)
                # Segments around ring: (0-1)=λ/4, (1-3)=λ/4, (3-2)=3λ/4, (2-0)=λ/4
                # Verify: From Port 0 (Σ): to Port 1 is λ/4 (-90°), to Port 2 is λ/4 (-90°) => IN-PHASE (0°)!
                #         To Port 3 (Δ): paths are λ/2 and λ => 180° out of phase => ISOLATED!
                #         From Port 3 (Δ): to Port 1 is λ/4 (-90°), to Port 2 is 3λ/4 (-270°) => 180° OUT-OF-PHASE!
                Y = np.zeros((4, 4), dtype=complex)
                self._add_tline_y_branch(Y, 0, 1, z_ring, th)
                self._add_tline_y_branch(Y, 1, 3, z_ring, th)
                self._add_tline_y_branch(Y, 3, 2, z_ring, 3.0 * th)
                self._add_tline_y_branch(Y, 2, 0, z_ring, th)
                S = self._y_to_s_nport(Y, z0)
                s11_a.append(S[0, 0])
                s21_a.append(S[1, 0])
                s31_a.append(S[2, 0])
                s41_a.append(S[3, 0])
                s24_a.append(S[1, 3])
                s34_a.append(S[2, 3])

            s11_a, s21_a, s31_a, s41_a, s24_a, s34_a = map(np.array, (s11_a, s21_a, s31_a, s41_a, s24_a, s34_a))
            s11_db = 20.0 * np.log10(np.maximum(np.abs(s11_a), eps))
            s21_db = 20.0 * np.log10(np.maximum(np.abs(s21_a), eps))
            s31_db = 20.0 * np.log10(np.maximum(np.abs(s31_a), eps))
            s41_db = 20.0 * np.log10(np.maximum(np.abs(s41_a), eps))

            ph_sum = np.angle(s21_a * np.conj(s31_a), deg=True)
            ph_diff = np.abs(np.angle(s24_a * np.conj(s34_a), deg=True))

            self.plt_dc_mag.setTitle("180° Rat-Race Hybrid: |S21| & |S31| (Sum Split), |S11| Return & |S41| Isolation")
            self.plt_dc_mag.plot(freqs, s21_db, pen=pg.mkPen('#51cf66', width=2.5), name="|S21| Out 2 (dB)")
            self.plt_dc_mag.plot(freqs, s31_db, pen=pg.mkPen('#339af0', width=2.2, style=Qt.PenStyle.DashLine), name="|S31| Out 3 (dB)")
            self.plt_dc_mag.plot(freqs, s11_db, pen=pg.mkPen('#ff6b6b', width=1.8), name="|S11| Return Loss (dB)")
            self.plt_dc_mag.plot(freqs, s41_db, pen=pg.mkPen('#fcc419', width=1.8), name="|S41| Σ-Δ Isolation (dB)")
            self.plt_dc_mag.addLine(x=f0_mhz, pen=pg.mkPen('#e5e9f0', width=1, style=Qt.PenStyle.DashLine))
            self.plt_dc_mag.setYRange(-50.0, 2.0)

            self.plt_dc_aux.setTitle("Sum Port (0°) & Difference Port (180°) Phase Balance")
            self.plt_dc_aux.setLabel('left', 'Phase Diff (deg)')
            self.plt_dc_aux.plot(freqs, ph_sum, pen=pg.mkPen('#51cf66', width=2.2), name="Sum Port ∠S21-∠S31 (0°)")
            self.plt_dc_aux.plot(freqs, ph_diff, pen=pg.mkPen('#cc5de8', width=2.2), name="Diff Port |∠S24-∠S34| (180°)")
            self.plt_dc_aux.addLine(y=180.0, pen=pg.mkPen('#fcc419', width=1, style=Qt.PenStyle.DashLine))
            self.plt_dc_aux.addLine(y=0.0, pen=pg.mkPen('#51cf66', width=1, style=Qt.PenStyle.DashLine))

            # Draw Circular Rat-Race Ring Geometry Schematic
            self.plt_dc_geom.setTitle(f"Rat-Race Ring Geometry (Circ. = 1.5 λg = {1.5*lam_g_mm:.1f} mm)")
            self.plt_dc_geom.setAspectLocked(True)
            self.plt_dc_geom.setXRange(-1.4, 1.4)
            self.plt_dc_geom.setYRange(-1.4, 1.4)
            self.plt_dc_geom.hideAxis('bottom')
            self.plt_dc_geom.hideAxis('left')
            ang_ring = np.linspace(0.0, 2.0 * np.pi, 200)
            self.plt_dc_geom.plot(np.cos(ang_ring), np.sin(ang_ring), pen=pg.mkPen('#339af0', width=3.0))
            # 4 ports at 0°, 60°, 120°, 300° (3 × 60° = 3×λ/4, 1 × 180° = 3λ/4)
            port_angles = np.deg2rad([90.0, 30.0, 150.0, -30.0])  # Σ(90°), P2(30°), P3(150°), Δ(-30°)
            px, py = np.cos(port_angles), np.sin(port_angles)
            for xi, yi in zip(px, py):
                self.plt_dc_geom.plot([xi, 1.25 * xi], [yi, 1.25 * yi], pen=pg.mkPen('#51cf66', width=2.5))
            self.plt_dc_geom.plot(px, py, pen=None, symbol='o', symbolSize=10, symbolBrush='#ff6b6b')

            idx0 = int(np.argmin(np.abs(freqs - f0_mhz)))
            qtr_mm = 0.25 * lam_g_mm
            ring_circ_mm = 1.5 * lam_g_mm
            ring_rad_mm = ring_circ_mm / (2.0 * np.pi)
            self.txt_dc_readout.setText(
                f"=== 180° RAT-RACE HYBRID @ {f0_mhz:.1f} MHz ===\n"
                f"Ring Impedance   : Z_ring = √2·Z0 = {z_ring:.2f} Ω\n"
                f"3 × λg/4 Arms    : {qtr_mm:.2f} mm each\n"
                f"1 × 3λg/4 Arm    : {3.0*qtr_mm:.2f} mm\n"
                f"Ring Circ. / Rad : {ring_circ_mm:.2f} mm  (R = {ring_rad_mm:.2f} mm)\n"
                f"@ f0 Split       : |S21|={s21_db[idx0]:.2f} dB, |S31|={s31_db[idx0]:.2f} dB\n"
                f"Phase (Σ / Δ)    : {ph_sum[idx0]:.2f}°  /  {ph_diff[idx0]:.2f}°\n"
                f"Return / Isol.   : |S11|={s11_db[idx0]:.1f} dB, |S41|={s41_db[idx0]:.1f} dB"
            )

    # =========================================================================
    # TAB 17: RF UNIT CONVERTERS, ATTENUATOR PADS & WORKSPACE MANAGER
    # =========================================================================
    def init_tab_utilities_workspace(self):
        tab = QWidget()
        main_layout = QGridLayout(tab)

        # ---------------------------------------------------------------------
        # PANEL 1: RF POWER, VOLTAGE & CURRENT CONVERTER
        # ---------------------------------------------------------------------
        pwr_grp = QGroupBox("1. RF Power, Voltage & Current Converter")
        pl = QGridLayout(pwr_grp)

        self.sp_ut_z0 = self.make_dspin(50.0, 1.0, 10000.0, 5.0, " Ω (Ref Z0)")
        self.cmb_ut_pmode = QComboBox()
        self.cmb_ut_pmode.addItems([
            "dBm",
            "Watts (W)",
            "Milliwatts (mW)",
            "V_rms (V)",
            "V_peak (V)",
            "V_pp (V)",
            "dBV",
            "dBμV"
        ])
        self.sp_ut_pval = self.make_dspin(0.0, -200.0, 1e6, 1.0, "", decimals=4)

        pl.addWidget(QLabel("System Impedance Z0:"), 0, 0)
        pl.addWidget(self.sp_ut_z0, 0, 1)
        pl.addWidget(QLabel("Input Quantity:"), 1, 0)
        pl.addWidget(self.cmb_ut_pmode, 1, 1)
        pl.addWidget(QLabel("Input Value:"), 2, 0)
        pl.addWidget(self.sp_ut_pval, 2, 1)

        self.txt_ut_pwr = QTextEdit()
        self.txt_ut_pwr.setReadOnly(True)
        pl.addWidget(self.txt_ut_pwr, 3, 0, 1, 2)

        for w in (self.sp_ut_z0, self.sp_ut_pval):
            w.valueChanged.connect(self.update_utilities_converters)
        self.cmb_ut_pmode.currentIndexChanged.connect(self.update_utilities_converters)

        # ---------------------------------------------------------------------
        # PANEL 2: VSWR, RETURN LOSS, |Γ| & MISMATCH LOSS CONVERTER
        # ---------------------------------------------------------------------
        mis_grp = QGroupBox("2. VSWR, Return Loss, |Γ| & Mismatch Loss")
        ml = QGridLayout(mis_grp)

        self.cmb_ut_mmode = QComboBox()
        self.cmb_ut_mmode.addItems([
            "VSWR (Ratio : 1)",
            "Return Loss (dB, positive)",
            "|Γ| Reflection Coeff. (0-1)",
            "Mismatch Loss (dB)",
            "Reflected Power (%)"
        ])
        self.sp_ut_mval = self.make_dspin(1.50, 0.0001, 1000.0, 0.1, "", decimals=4)

        ml.addWidget(QLabel("Input Metric:"), 0, 0)
        ml.addWidget(self.cmb_ut_mmode, 0, 1)
        ml.addWidget(QLabel("Input Value:"), 1, 0)
        ml.addWidget(self.sp_ut_mval, 1, 1)

        self.txt_ut_mis = QTextEdit()
        self.txt_ut_mis.setReadOnly(True)
        ml.addWidget(self.txt_ut_mis, 2, 0, 1, 2)

        self.sp_ut_mval.valueChanged.connect(self.update_utilities_converters)
        self.cmb_ut_mmode.currentIndexChanged.connect(self.update_utilities_converters)

        # ---------------------------------------------------------------------
        # PANEL 3: FREQUENCY, WAVELENGTH, SKIN DEPTH & SURFACE ROUGHNESS
        # ---------------------------------------------------------------------
        skn_grp = QGroupBox("3. Wavelength, Skin Depth & Roughness Factor")
        sl = QGridLayout(skn_grp)

        self.sp_ut_freq = self.make_dspin(2450.0, 0.001, 300000.0, 50.0, " MHz")
        self.sp_ut_er = self.make_dspin(3.48, 1.0, 100.0, 0.1, " (ε_r / ε_eff)")
        self.cmb_ut_metal = QComboBox()
        self.cmb_ut_metal.addItems([
            "Copper (σ = 5.80e7 S/m, μr = 1)",
            "Silver (σ = 6.30e7 S/m, μr = 1)",
            "Gold (σ = 4.10e7 S/m, μr = 1)",
            "Aluminum (σ = 3.50e7 S/m, μr = 1)",
            "Nickel (σ = 1.43e7 S/m, μr = 100)",
            "Brass (σ = 1.50e7 S/m, μr = 1)",
            "Custom Conductor"
        ])
        self.cmb_ut_metal.currentIndexChanged.connect(self.apply_ut_metal_preset)
        self.sp_ut_sigma = self.make_dspin(5.80e7, 1e4, 1e9, 1e6, " S/m")
        self.sp_ut_mur = self.make_dspin(1.0, 0.5, 5000.0, 1.0, " (μ_r)")
        self.sp_ut_rq = self.make_dspin(0.80, 0.0, 50.0, 0.1, " μm (RMS Rough. Rq)")

        skn_fields = [
            ("Operating Freq:", self.sp_ut_freq),
            ("Dielectric ε_eff:", self.sp_ut_er),
            ("Conductor Preset:", self.cmb_ut_metal),
            ("Conductivity σ:", self.sp_ut_sigma),
            ("Rel. Perm. μ_r:", self.sp_ut_mur),
            ("Surface Rq (RMS):", self.sp_ut_rq),
        ]
        for idx, (lbl, w) in enumerate(skn_fields):
            sl.addWidget(QLabel(lbl), idx, 0)
            sl.addWidget(w, idx, 1)
            if hasattr(w, 'valueChanged'):
                w.valueChanged.connect(self.update_utilities_converters)

        self.txt_ut_skin = QTextEdit()
        self.txt_ut_skin.setReadOnly(True)
        sl.addWidget(self.txt_ut_skin, len(skn_fields), 0, 1, 2)

        # ---------------------------------------------------------------------
        # PANEL 4: RESISTIVE ATTENUATOR PAD DESIGNER (PI, T, BRIDGED-T, MIN-LOSS)
        # ---------------------------------------------------------------------
        att_grp = QGroupBox("4. Resistive Attenuator Pad & Power Dissipation Designer")
        al = QGridLayout(att_grp)

        self.cmb_ut_att = QComboBox()
        self.cmb_ut_att.addItems([
            "Symmetric Pi (Π) Pad",
            "Symmetric Tee (T) Pad",
            "Bridged-T Pad",
            "Minimum-Loss L-Pad (Z1 -> Z2)"
        ])
        self.sp_ut_att_db = self.make_dspin(10.0, 0.1, 60.0, 1.0, " dB (Attenuation)")
        self.sp_ut_att_z1 = self.make_dspin(50.0, 1.0, 5000.0, 5.0, " Ω (Z0 / Z1)")
        self.sp_ut_att_z2 = self.make_dspin(75.0, 1.0, 5000.0, 5.0, " Ω (Z2 Min-Loss)")
        self.sp_ut_att_pin = self.make_dspin(1.0, 0.001, 10000.0, 0.5, " W (RF Pin)")

        att_fields = [
            ("Pad Topology:", self.cmb_ut_att),
            ("Target Attenuation:", self.sp_ut_att_db),
            ("System Z0 / Port Z1:", self.sp_ut_att_z1),
            ("Port Z2 (Min-Loss):", self.sp_ut_att_z2),
            ("Input RF Power:", self.sp_ut_att_pin),
        ]
        for idx, (lbl, w) in enumerate(att_fields):
            al.addWidget(QLabel(lbl), idx, 0)
            al.addWidget(w, idx, 1)
            if hasattr(w, 'valueChanged'):
                w.valueChanged.connect(self.update_utilities_converters)
            elif hasattr(w, 'currentIndexChanged'):
                w.currentIndexChanged.connect(self.update_utilities_converters)

        self.txt_ut_att = QTextEdit()
        self.txt_ut_att.setReadOnly(True)
        al.addWidget(self.txt_ut_att, len(att_fields), 0, 1, 2)

        # ---------------------------------------------------------------------
        # PANEL 5: WORKSPACE PROJECT MANAGER (SAVE / LOAD JSON, RESET, EXPORTS)
        # ---------------------------------------------------------------------
        ws_grp = QGroupBox("5. Workspace Manager (Save/Load All 17 Tabs & Export Lab Reports)")
        wl = QGridLayout(ws_grp)

        btn_save_ws = QPushButton("Save Full Workspace (.json)")
        btn_save_ws.clicked.connect(self.save_workspace_json)

        btn_load_ws = QPushButton("Load Workspace (.json)")
        btn_load_ws.clicked.connect(self.load_workspace_json)

        btn_reset_ws = QPushButton("Reset All Tabs to Defaults")
        btn_reset_ws.clicked.connect(self.reset_workspace_defaults)

        self.cmb_ut_export_tab = QComboBox()
        for i in range(self.tabs.count()):
            self.cmb_ut_export_tab.addItem(self.tabs.tabText(i))
        self.cmb_ut_export_tab.addItem("17. Utilities & Workspace")

        btn_export_png = QPushButton("Export Selected Tab Screenshot (.png)")
        btn_export_png.clicked.connect(self.export_tab_screenshot)

        btn_export_rpt = QPushButton("Export All Tab Readouts Summary (.txt)")
        btn_export_rpt.clicked.connect(self.export_summary_report)

        self.txt_ut_wslog = QTextEdit()
        self.txt_ut_wslog.setReadOnly(True)
        self.txt_ut_wslog.setText(
            "Workspace Manager Ready.\n"
            "• Save/Load captures every spinbox, dropdown, checkbox, and RF Chain table across all 17 tabs.\n"
            "• Export PNG captures any tab at full window resolution for homework or lab reports.\n"
            "• Export Summary compiles all numerical readouts into one timestamped .txt report."
        )

        wl.addWidget(btn_save_ws, 0, 0)
        wl.addWidget(btn_load_ws, 0, 1)
        wl.addWidget(btn_reset_ws, 0, 2)
        wl.addWidget(QLabel("Target Tab for PNG:"), 1, 0)
        wl.addWidget(self.cmb_ut_export_tab, 1, 1)
        wl.addWidget(btn_export_png, 1, 2)
        wl.addWidget(btn_export_rpt, 2, 0, 1, 3)
        wl.addWidget(self.txt_ut_wslog, 3, 0, 1, 3)

        # Assemble 2x3 balanced dashboard grid
        main_layout.addWidget(pwr_grp, 0, 0)
        main_layout.addWidget(mis_grp, 0, 1)
        main_layout.addWidget(skn_grp, 0, 2)
        main_layout.addWidget(att_grp, 1, 0)
        main_layout.addWidget(ws_grp, 1, 1, 1, 2)

        self.tabs.addTab(tab, "17. Utilities & Workspace")
        self.update_utilities_converters()

    def apply_ut_metal_preset(self, idx):
        presets = [
            (5.80e7, 1.0),
            (6.30e7, 1.0),
            (4.10e7, 1.0),
            (3.50e7, 1.0),
            (1.43e7, 100.0),
            (1.50e7, 1.0),
        ]
        if idx < len(presets):
            sig, mur = presets[idx]
            self.sp_ut_sigma.blockSignals(True)
            self.sp_ut_mur.blockSignals(True)
            self.sp_ut_sigma.setValue(sig)
            self.sp_ut_mur.setValue(mur)
            self.sp_ut_sigma.blockSignals(False)
            self.sp_ut_mur.blockSignals(False)
            self.update_utilities_converters()

    def update_utilities_converters(self):
        # --- 1. Power / Voltage Converter ---
        z0 = self.sp_ut_z0.value()
        pmode = self.cmb_ut_pmode.currentIndex()
        pval = self.sp_ut_pval.value()

        if pmode == 0:    # dBm
            p_w = 10.0 ** ((pval - 30.0) / 10.0)
        elif pmode == 1:  # W
            if pval<=0:
                self.txt_ut_pwr.setText("Power in W must be positive. Use dBm for logarithmic levels."); return
            p_w = pval
        elif pmode == 2:  # mW
            if pval<=0:
                self.txt_ut_pwr.setText("Power in mW must be positive."); return
            p_w = pval*1e-3
        elif pmode == 3:  # V_rms
            p_w = max((pval ** 2) / z0, 1e-21)
        elif pmode == 4:  # V_peak
            p_w = max(((pval / math.sqrt(2.0)) ** 2) / z0, 1e-21)
        elif pmode == 5:  # V_pp
            p_w = max(((pval / (2.0 * math.sqrt(2.0))) ** 2) / z0, 1e-21)
        elif pmode == 6:  # dBV (re 1 Vrms)
            v_r = 10.0 ** (pval / 20.0)
            p_w = max((v_r ** 2) / z0, 1e-21)
        else:             # dBuV (re 1 uVrms)
            v_r = (10.0 ** (pval / 20.0)) * 1e-6
            p_w = max((v_r ** 2) / z0, 1e-21)

        p_mw = p_w * 1e3
        p_dbm = 10.0 * math.log10(p_mw)
        p_dbw = 10.0 * math.log10(p_w)
        v_rms = math.sqrt(p_w * z0)
        v_pk = v_rms * math.sqrt(2.0)
        v_pp = 2.0 * v_pk
        i_rms_ma = (v_rms / z0) * 1e3
        dbv = 20.0 * math.log10(max(v_rms, 1e-18))
        dbuv = 20.0 * math.log10(max(v_rms * 1e6, 1e-18))

        self.txt_ut_pwr.setText(
            f"=== EQUIVALENT LEVELS (Z0 = {z0:.1f} Ω) ===\n"
            f"Power (dBm / dBW): {p_dbm:+.3f} dBm  |  {p_dbw:+.3f} dBW\n"
            f"Power (W / mW)   : {p_w:.6g} W  |  {p_mw:.6g} mW\n"
            f"Voltage V_rms    : {v_rms:.6g} V\n"
            f"Voltage V_peak   : {v_pk:.6g} V\n"
            f"Voltage V_pp     : {v_pp:.6g} V\n"
            f"dBV / dBμV       : {dbv:+.3f} dBV  |  {dbuv:+.3f} dBμV\n"
            f"RMS Current      : {i_rms_ma:.4g} mA"
        )

        # --- 2. VSWR / Return Loss / Reflection Converter ---
        mmode = self.cmb_ut_mmode.currentIndex()
        mval = self.sp_ut_mval.value()

        if mmode == 0:    # VSWR
            vswr_in = max(1.0, mval)
            gamma = (vswr_in - 1.0) / (vswr_in + 1.0)
        elif mmode == 1:  # Return Loss (dB, positive)
            rl_in = max(0.0, abs(mval))
            gamma = 10.0 ** (-rl_in / 20.0)
        elif mmode == 2:  # |Gamma|
            gamma = min(max(mval, 0.0), 1.0)
        elif mmode == 3:  # Mismatch Loss (dB)
            ml_in = max(0.0, abs(mval))
            gamma = math.sqrt(max(0.0, 1.0 - 10.0 ** (-ml_in / 10.0)))
        else:             # Reflected Power (%)
            rp_frac = min(max(mval / 100.0, 0.0), 1.0)
            gamma = math.sqrt(rp_frac)

        gamma = min(max(gamma, 0.), 1.)
        vswr = (1+gamma)/(1-gamma) if gamma<1 else float('inf')
        rl_db = -20*math.log10(gamma) if gamma>0 else float('inf')
        ml_db = -10*math.log10(1-gamma**2) if gamma<1 else float('inf')
        refl_pct = 100.0 * (gamma ** 2)
        trans_pct = 100.0 - refl_pct

        self.txt_ut_mis.setText(
            f"=== MISMATCH CONVERSION ===\n"
            f"VSWR             : {vswr:.4f} : 1\n"
            f"Return Loss (RL) : {rl_db:.3f} dB  (|S11| = {-rl_db:.3f} dB)\n"
            f"Reflection |Γ|   : {gamma:.5f}\n"
            f"Mismatch Loss    : {ml_db:.4f} dB\n"
            f"Reflected Power  : {refl_pct:.3f}%\n"
            f"Accepted Power   : {trans_pct:.3f}% (not necessarily radiated or transmitted through)"
        )

        # --- 3. Frequency, Wavelength, Skin Depth & Hammerstad Roughness ---
        c0 = 299792458.0
        mu0 = 4.0 * math.pi * 1e-7
        f_hz = self.sp_ut_freq.value() * 1e6
        er = self.sp_ut_er.value()
        sigma = self.sp_ut_sigma.value()
        mur = self.sp_ut_mur.value()
        rq_m = self.sp_ut_rq.value() * 1e-6

        lam0_mm = (c0 / f_hz) * 1e3
        vp = c0 / math.sqrt(er)
        vf_pct = 100.0 / math.sqrt(er)
        lamg_mm = (vp / f_hz) * 1e3
        delta_m = 1.0 / math.sqrt(math.pi * f_hz * mu0 * mur * sigma)
        delta_um = delta_m * 1e6
        rs_mohm = (1.0 / (sigma * delta_m)) * 1e3

        # Hammerstad-Bekkadal conductor roughness factor K_sr
        ksr = 1.0 + (2.0 / math.pi) * math.atan(1.4 * ((rq_m / max(delta_m, 1e-12)) ** 2))

        self.txt_ut_skin.setText(
            f"=== EM & CONDUCTOR METRICS ===\n"
            f"Free-Space λ0    : {lam0_mm:.3f} mm  (λ0/4 = {lam0_mm/4:.3f} mm)\n"
            f"Guided λg        : {lamg_mm:.3f} mm  (λg/4 = {lamg_mm/4:.3f} mm, λg/2 = {lamg_mm/2:.3f} mm)\n"
            f"Phase Vel. / VF  : {vp/1e8:.4f}×10⁸ m/s  ({vf_pct:.2f}% of c)\n"
            f"Skin Depth (δ)   : {delta_um:.4f} μm\n"
            f"Surface Res. Rs  : {rs_mohm:.3f} mΩ/sq\n"
            f"Hammerstad K_sr  : {ksr:.4f}×  (Effective Rs = {rs_mohm*ksr:.3f} mΩ/sq)"
        )

        # --- 4. Resistive Attenuator Pad Designer ---
        att_mode = self.cmb_ut_att.currentIndex()
        att_db = self.sp_ut_att_db.value()
        z1 = self.sp_ut_att_z1.value()
        z2 = self.sp_ut_att_z2.value()
        pin_w = self.sp_ut_att_pin.value()
        K_v = 10.0 ** (att_db / 20.0)  # Voltage ratio V_in / V_out (> 1)
        pout_w = pin_w / (K_v ** 2)
        ptot_diss = pin_w - pout_w

        if att_mode == 0:  # Symmetric Pi Pad
            r_shunt = z1 * (K_v + 1.0) / max(K_v - 1.0, 1e-9)
            r_series = z1 * (K_v ** 2 - 1.0) / (2.0 * K_v)
            # Exact power dissipation in R_shunt1 (input), R_series, R_shunt2 (output)
            v_in = math.sqrt(pin_w * z1)
            v_out = v_in / K_v
            p_r1 = (v_in ** 2) / r_shunt
            p_r3 = (v_out ** 2) / r_shunt
            p_r2 = ((v_in - v_out) ** 2) / r_series
            att_text = (
                f"=== SYMMETRIC PI (Π) PAD ({att_db:.2f} dB @ {z1:.1f} Ω) ===\n"
                f"Shunt R1 (In)    : {r_shunt:.2f} Ω   (Diss: {p_r1:.4f} W)\n"
                f"Series R2 (Mid)  : {r_series:.2f} Ω   (Diss: {p_r2:.4f} W)\n"
                f"Shunt R3 (Out)   : {r_shunt:.2f} Ω   (Diss: {p_r3:.4f} W)\n"
                f"Total Heat / Pout: {ptot_diss:.4f} W  /  {pout_w:.4f} W"
            )
        elif att_mode == 1:  # Symmetric Tee Pad
            r_series = z1 * (K_v - 1.0) / (K_v + 1.0)
            r_shunt = z1 * (2.0 * K_v) / max(K_v ** 2 - 1.0, 1e-9)
            i_in = math.sqrt(pin_w / z1)
            i_out = i_in / K_v
            p_r1 = (i_in ** 2) * r_series
            p_r3 = (i_out ** 2) * r_series
            p_r2 = ((i_in - i_out) ** 2) * r_shunt
            att_text = (
                f"=== SYMMETRIC TEE (T) PAD ({att_db:.2f} dB @ {z1:.1f} Ω) ===\n"
                f"Series R1 (In)   : {r_series:.2f} Ω   (Diss: {p_r1:.4f} W)\n"
                f"Shunt R2 (Mid)   : {r_shunt:.2f} Ω   (Diss: {p_r2:.4f} W)\n"
                f"Series R3 (Out)  : {r_series:.2f} Ω   (Diss: {p_r3:.4f} W)\n"
                f"Total Heat / Pout: {ptot_diss:.4f} W  /  {pout_w:.4f} W"
            )
        elif att_mode == 2:  # Bridged-T Pad
            r_bridge = z1 * (K_v - 1.0)
            r_shunt = z1 / max(K_v - 1.0, 1e-9)
            # Standard bridged-T has two fixed Z0 series resistors + R_bridge + R_shunt
            v_in = math.sqrt(pin_w * z1)
            v_out = v_in / K_v
            v_mid = v_in * (r_shunt / (z1 + r_shunt))
            # Exact nodal check: v_mid = v_in / (1 + (K_v - 1)) = v_in / K_v? Wait: solve exact nodal voltage at center node
            # Center node connects to Vin via Z0, Vout via Z0, Gnd via R_shunt:
            # (V_m - V_in)/Z0 + (V_m - V_out)/Z0 + V_m/R_shunt = 0 => V_m*(2/Z0 + (K-1)/Z0) = (V_in + V_out)/Z0
            v_m = (v_in + v_out) / (K_v + 1.0)
            p_rb = ((v_in - v_out) ** 2) / max(r_bridge, 1e-12)
            p_rs = (v_m ** 2) / max(r_shunt, 1e-12)
            p_z_in = ((v_in - v_m) ** 2) / z1
            p_z_out = ((v_m - v_out) ** 2) / z1
            att_text = (
                f"=== BRIDGED-T PAD ({att_db:.2f} dB @ {z1:.1f} Ω) ===\n"
                f"Bridge R_bridge  : {r_bridge:.2f} Ω   (Diss: {p_rb:.4f} W)\n"
                f"Shunt R_shunt    : {r_shunt:.2f} Ω   (Diss: {p_rs:.4f} W)\n"
                f"2× Fixed Arms Z0 : {z1:.2f} Ω   (In: {p_z_in:.4f} W, Out: {p_z_out:.4f} W)\n"
                f"Total Heat / Pout: {ptot_diss:.4f} W  /  {pout_w:.4f} W"
            )
        else:  # Minimum-Loss Asymmetric L-Pad (Z1 <-> Z2)
            z_hi = max(z1, z2)
            z_lo = min(z1, z2)
            if abs(z_hi - z_lo) < 1e-6:
                att_text = "=== MINIMUM-LOSS L-PAD ===\nZ1 == Z2: No matching pad needed (0.00 dB loss)."
            else:
                r_ser = math.sqrt(z_hi * (z_hi - z_lo))
                r_shu = z_lo * math.sqrt(z_hi / (z_hi - z_lo))
                min_loss_db = 20.0 * math.log10(math.sqrt(z_hi / z_lo) + math.sqrt(z_hi / z_lo - 1.0))
                p_out_ml = pin_w * (10.0 ** (-min_loss_db / 10.0))
                side_hi = "Port 1" if z1 >= z2 else "Port 2"
                side_lo = "Port 2" if z1 >= z2 else "Port 1"
                att_text = (
                    f"=== MINIMUM-LOSS L-PAD ({z1:.1f} Ω <-> {z2:.1f} Ω) ===\n"
                    f"Min Insertion Loss: {min_loss_db:.3f} dB\n"
                    f"Series R ({side_hi} {z_hi:.0f}Ω): {r_ser:.2f} Ω\n"
                    f"Shunt R  ({side_lo} {z_lo:.0f}Ω): {r_shu:.2f} Ω\n"
                    f"Output Power      : {p_out_ml:.4f} W (Heat: {pin_w - p_out_ml:.4f} W)"
                )

        self.txt_ut_att.setText(att_text)

    # =========================================================================
    # WORKSPACE SERIALIZATION, RESTORE & EXPORT HELPERS
    # =========================================================================
    def collect_workspace_state(self):
        state = {
            "meta": {
                "app": "RFMasterSuite",
                "tabs": self.tabs.count(),
                "saved_at": datetime.now().isoformat(timespec="seconds"),
                "active_tab": self.tabs.currentIndex(),
            },
            "double_spins": {},
            "int_spins": {},
            "combos": {},
            "checks": {},
            "chain_table": [],
        }

        for attr_name, obj in self.__dict__.items():
            if isinstance(obj, QDoubleSpinBox):
                state["double_spins"][attr_name] = float(obj.value())
            elif isinstance(obj, QSpinBox):
                state["int_spins"][attr_name] = int(obj.value())
            elif isinstance(obj, QComboBox):
                state["combos"][attr_name] = int(obj.currentIndex())
            elif isinstance(obj, QCheckBox):
                state["checks"][attr_name] = bool(obj.isChecked())

        if hasattr(self, "tbl_chain"):
            for r in range(self.tbl_chain.rowCount()):
                row_vals = []
                for c in range(self.tbl_chain.columnCount()):
                    item = self.tbl_chain.item(r, c)
                    row_vals.append(item.text() if item is not None else "")
                state["chain_table"].append(row_vals)

        return state

    def apply_workspace_state(self, state):
        # Block all widget signals during bulk restore
        widgets = []
        for attr_name, obj in self.__dict__.items():
            if isinstance(obj, (QDoubleSpinBox, QSpinBox, QComboBox, QCheckBox)):
                obj.blockSignals(True)
                widgets.append(obj)

        for name, val in state.get("double_spins", {}).items():
            w = getattr(self, name, None)
            if isinstance(w, QDoubleSpinBox):
                w.setValue(float(val))
        for name, val in state.get("int_spins", {}).items():
            w = getattr(self, name, None)
            if isinstance(w, QSpinBox):
                w.setValue(int(val))
        for name, val in state.get("combos", {}).items():
            w = getattr(self, name, None)
            if isinstance(w, QComboBox) and 0 <= int(val) < w.count():
                w.setCurrentIndex(int(val))
        for name, val in state.get("checks", {}).items():
            w = getattr(self, name, None)
            if isinstance(w, QCheckBox):
                w.setChecked(bool(val))

        if hasattr(self, "tbl_chain") and state.get("chain_table"):
            self.tbl_chain.blockSignals(True)
            self.tbl_chain.setRowCount(0)
            for row_vals in state["chain_table"]:
                r = self.tbl_chain.rowCount()
                self.tbl_chain.insertRow(r)
                for c, val in enumerate(row_vals[:self.tbl_chain.columnCount()]):
                    self.tbl_chain.setItem(r, c, QTableWidgetItem(str(val)))
            self.tbl_chain.blockSignals(False)

        for w in widgets:
            w.blockSignals(False)

        # Refresh all 17 tabs cleanly
        self.refresh_all_tabs()

    def refresh_all_tabs(self):
        update_methods = [
            "update_network_analysis",
            "update_chain_analysis",
            "update_tline_analysis",
            "update_propagation_analysis",
            "update_modulation_analysis",
            "update_filter_analysis",
            "update_phased_array_analysis",
            "update_radar_analysis",
            "update_mixer_spur_analysis",
            "update_amp_stability_analysis",
            "update_power_amp_analysis",
            "update_oscillator_analysis",
            "update_pll_analysis",
            "update_stab_bias_analysis",
            "update_nonlinear_imd_analysis",
            "update_dist_couplers_analysis",
            "update_utilities_converters",
        ]
        for mname in update_methods:
            fn = getattr(self, mname, None)
            if callable(fn):
                fn()

    def save_workspace_json(self):
        path, _ = QFileDialog.getSaveFileName(
            self, "Save RF Suite Workspace", "rf_workspace.json", "JSON Workspace (*.json);;All Files (*)"
        )
        if not path:
            return
        try:
            state = self.collect_workspace_state()
            with open(path, "w", encoding="utf-8") as f:
                json.dump(state, f, indent=2)
            self.txt_ut_wslog.setText(
                f"Saved workspace successfully:\n{path}\n"
                f"Captured {len(state['double_spins'])} float inputs, {len(state['int_spins'])} int inputs, "
                f"{len(state['combos'])} dropdowns, {len(state['checks'])} checkboxes, "
                f"and {len(state['chain_table'])} RF chain stages."
            )
        except Exception as e:
            QMessageBox.critical(self, "Save Workspace Error", str(e))

    def load_workspace_json(self):
        path, _ = QFileDialog.getOpenFileName(
            self, "Load RF Suite Workspace", "", "JSON Workspace (*.json);;All Files (*)"
        )
        if not path:
            return
        try:
            with open(path, "r", encoding="utf-8") as f:
                state = json.load(f)
            self.apply_workspace_state(state)
            self.txt_ut_wslog.setText(
                f"Loaded workspace successfully:\n{path}\n"
                f"Saved timestamp: {state.get('meta', {}).get('saved_at', 'Unknown')}\n"
                f"All 17 tabs refreshed."
            )
        except Exception as e:
            QMessageBox.critical(self, "Load Workspace Error", str(e))

    def reset_workspace_defaults(self):
        if hasattr(self, "_default_workspace"):
            self.apply_workspace_state(self._default_workspace)
            self.txt_ut_wslog.setText("All 17 tabs reset to factory default values.")

    def export_tab_screenshot(self):
        tab_idx = self.cmb_ut_export_tab.currentIndex()
        if not (0 <= tab_idx < self.tabs.count()):
            return
        tab_name = self.tabs.tabText(tab_idx).replace(" ", "_").replace("/", "-").replace(".", "")
        path, _ = QFileDialog.getSaveFileName(
            self, "Export Tab Screenshot", f"{tab_name}.png", "PNG Image (*.png)"
        )
        if not path:
            return
        try:
            prev_idx = self.tabs.currentIndex()
            self.tabs.setCurrentIndex(tab_idx)
            QApplication.processEvents()
            pixmap = self.tabs.widget(tab_idx).grab()
            pixmap.save(path, "PNG")
            self.tabs.setCurrentIndex(prev_idx)
            self.txt_ut_wslog.setText(f"Exported screenshot of '{self.tabs.tabText(tab_idx)}' to:\n{path}")
        except Exception as e:
            QMessageBox.critical(self, "Export Screenshot Error", str(e))

    def export_summary_report(self):
        path, _ = QFileDialog.getSaveFileName(
            self, "Export Full Engineering Summary", "rf_suite_report.txt", "Text Report (*.txt)"
        )
        if not path:
            return
        try:
            readouts = [
                ("TAB 1: TOUCHSTONE & SMITH", "txt_net_readout"),
                ("TAB 2: CASCADED RF CHAIN", "txt_chain_summary"),
                ("TAB 3: SUBSTRATES & T-LINES", "txt_tl_readout"),
                ("TAB 4: PROPAGATION & KNIFE-EDGE", "txt_prop_readout"),
                ("TAB 5: DIGITAL MODULATION", "txt_mod_readout"),
                ("TAB 6: FILTERS & MATCHING", "txt_flt_readout"),
                ("TAB 7: PHASED ARRAY", "txt_pa_readout"),
                ("TAB 8: RADAR & DOPPLER", "txt_rad_readout"),
                ("TAB 9: MIXER SPURS & PLAN", "txt_mx_readout"),
                ("TAB 10: AMP STABILITY & CIRCLES", "txt_amp_readout"),
                ("TAB 11: POWER AMP & LOAD-LINE", "txt_pwr_readout"),
                ("TAB 12: RF OSCILLATORS", "txt_osc_readout"),
                ("TAB 13: PLL & PHASE NOISE", "txt_pll_readout"),
                ("TAB 14: STABILIZATION & BIAS", "txt_sb_readout"),
                ("TAB 15: NONLINEAR IM3 & AM-PM", "txt_nl_readout"),
                ("TAB 16: DIST. MATCH & COUPLERS", "txt_dc_readout"),
                ("TAB 17: POWER CONVERTER", "txt_ut_pwr"),
                ("TAB 17: MISMATCH CONVERTER", "txt_ut_mis"),
                ("TAB 17: SKIN DEPTH & WAVELENGTH", "txt_ut_skin"),
                ("TAB 17: ATTENUATOR PAD", "txt_ut_att"),
            ]
            lines = [
                "======================================================================",
                "  ALL-IN-ONE RF ENGINEERING SUITE — SUMMARY REPORT",
                f"  Generated: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}",
                "======================================================================\n",
            ]
            for title, attr in readouts:
                w = getattr(self, attr, None)
                if isinstance(w, QTextEdit):
                    lines.append(f"[{title}]")
                    lines.append(w.toPlainText().strip())
                    lines.append("\n" + "-" * 70 + "\n")
            with open(path, "w", encoding="utf-8") as f:
                f.write("\n".join(lines))
            self.txt_ut_wslog.setText(f"Exported full 17-tab summary report to:\n{path}")
        except Exception as e:
            QMessageBox.critical(self, "Export Report Error", str(e))

    # =========================================================================
    # HELPER SPINBOX CONSTRUCTORS
    # =========================================================================
    def make_dspin(self, val, vmin, vmax, step, suffix="", decimals=2):
        sp = QDoubleSpinBox()
        sp.setDecimals(decimals)
        sp.setRange(vmin, vmax)
        sp.setSingleStep(step)
        sp.setValue(val)
        sp.setSuffix(suffix)
        return sp

    def make_spin(self, val, vmin, vmax, step):
        sp = QSpinBox()
        sp.setRange(vmin, vmax)
        sp.setSingleStep(step)
        sp.setValue(val)
        return sp


if __name__ == "__main__":
    app = QApplication(sys.argv)
    window = RFMasterSuite()
    window.show()
    sys.exit(app.exec())
