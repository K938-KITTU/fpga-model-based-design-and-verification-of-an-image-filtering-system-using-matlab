# ==============================================================================
# EDIT ONLY THESE TWO LINES BEFORE RUNNING IN ANSYS HFSS (Tools -> Run Script)
# ==============================================================================
STUDENT_ID = "ENTER_8_DIGIT_ID"
STUDENT_NAME = "ENTER_FULL_NAME"
# ==============================================================================

import math
import os

C0 = 2.99792458e8
MU0 = 4.0e-7 * math.pi
EPS0 = 1.0 / (MU0 * C0 * C0)
SIGMA_CU = 5.8e7

SUBSTRATES = [
    ("FR-4", "FR4_epoxy", 4.40, 0.020, [0.10, 0.20, 0.25, 0.51, 0.79, 1.00, 1.57], "Low"),
    ("Rogers RO4003C", "Rogers_RO4003C_Custom", 3.38, 0.0027, [0.203, 0.305, 0.508, 0.813, 1.524], "Moderate"),
    ("Rogers 5880", "Rogers_RT_duroid_5880_Custom", 2.20, 0.0009, [0.127, 0.254, 0.508, 0.787, 1.575, 3.175], "High"),
    ("Taconic RF-35", "Taconic_RF35_Custom", 3.50, 0.0018, [0.127, 0.254, 0.508, 0.762, 1.524, 3.048], "Moderate"),
    ("Isola Astra MT77", "Isola_Astra_MT77_Custom", 3.00, 0.0017, [0.051, 0.102, 0.152, 0.203, 0.254, 0.406, 0.508, 0.762], "Moderate-High"),
]


def _bessel_j0(x):
    n = 64
    h = math.pi / n
    total = 0.5 * (math.cos(0.0) + math.cos(0.0))
    for i in range(1, n):
        total += math.cos(x * math.sin(i * h))
    return total / n


def _slot_conductances(k0, w_m, l_m):
    n = 600
    a = 1e-6
    b = math.pi - 1e-6
    h = (b - a) / n
    g1_sum = 0.0
    g12_sum = 0.0
    for i in range(n + 1):
        theta = a + i * h
        wt = 0.5 if (i == 0 or i == n) else 1.0
        ct = math.cos(theta)
        st = math.sin(theta)
        if abs(ct) > 1e-7:
            s_term = math.sin(0.5 * k0 * w_m * ct) / ct
        else:
            s_term = 0.5 * k0 * w_m
        base = s_term * s_term * st * st * st
        g1_sum += wt * base
        g12_sum += wt * base * _bessel_j0(k0 * l_m * st)
    coeff = h / (120.0 * math.pi * math.pi)
    return coeff * g1_sum, coeff * g12_sum


def _microstrip_width(z0, er, h_m):
    a = (z0 / 60.0) * math.sqrt((er + 1.0) / 2.0) + ((er - 1.0) / (er + 1.0)) * (0.23 + 0.11 / er)
    w_over_h_narrow = (8.0 * math.exp(a)) / (math.exp(2.0 * a) - 2.0)
    if w_over_h_narrow < 2.0:
        return w_over_h_narrow * h_m
    b = (377.0 * math.pi) / (2.0 * z0 * math.sqrt(er))
    w_over_h_wide = (2.0 / math.pi) * (
        b - 1.0 - math.log(2.0 * b - 1.0)
        + ((er - 1.0) / (2.0 * er)) * (math.log(b - 1.0) + 0.39 - 0.61 / er)
    )
    return w_over_h_wide * h_m


def _design_patch(f0_ghz, sub_tuple):
    sub_name, hfss_mat, er, tan_d, thicknesses, cost = sub_tuple
    f0 = f0_ghz * 1e9
    lambda0 = C0 / f0
    k0 = 2.0 * math.pi / lambda0
    cost_pen = {"Low": 0.0, "Moderate": 0.15, "Moderate-High": 0.25, "High": 0.30}.get(cost, 0.3)
    rows = []
    for h_mm in thicknesses:
        h = h_mm * 1e-3
        w = (C0 / (2.0 * f0)) * math.sqrt(2.0 / (er + 1.0))
        er_eff = (er + 1.0) / 2.0 + ((er - 1.0) / 2.0) * ((1.0 + 12.0 * (h / w)) ** (-0.5))
        delta_l = 0.412 * h * ((er_eff + 0.3) * (w / h + 0.264)) / ((er_eff - 0.258) * (w / h + 0.8))
        l_eff = C0 / (2.0 * f0 * math.sqrt(er_eff))
        l = l_eff - 2.0 * delta_l
        lambda_g = lambda0 / math.sqrt(er_eff)
        g1, g12 = _slot_conductances(k0, w, l)
        rin_edge = 1.0 / (2.0 * (g1 + g12))
        inset_valid = rin_edge > 50.0
        y0 = (l / math.pi) * math.acos(math.sqrt(50.0 / rin_edge)) if inset_valid else 0.0
        wf = _microstrip_width(50.0, er, h)
        gap = max(0.25e-3, min(wf * 0.5, 0.5 * h))
        l_feed_ext = max(0.20 * lambda_g, 6.0 * h)
        wg = max(w + 6.0 * h, w + 4.0 * wf)
        lg = l + 6.0 * h + l_feed_ext
        q_r = (2.0 * math.pi * f0 * (EPS0 * er_eff * w * l / (4.0 * h))) / (g1 + g12)
        q_d = 1.0 / tan_d
        q_c = h * math.sqrt(math.pi * f0 * MU0 * SIGMA_CU)
        q_t = 1.0 / (1.0 / q_r + 1.0 / q_d + 1.0 / q_c)
        vswr = (1.0 + 10.0 ** (-0.5)) / (1.0 - 10.0 ** (-0.5))
        bw_pct = ((vswr - 1.0) / (q_t * math.sqrt(vswr))) * 100.0
        eff_pct = (q_t / q_r) * 100.0
        h_over_l0 = h / lambda0
        score = (
            3.0 * abs(h_over_l0 - 0.032)
            + 40.0 * tan_d
            + 0.20 * cost_pen
            - 0.08 * min(bw_pct, 6.0)
        )
        rows.append({
            "substrate": sub_name,
            "hfss_mat": hfss_mat,
            "er": er,
            "tan_d": tan_d,
            "h_mm": h_mm,
            "W_mm": w * 1e3,
            "L_mm": l * 1e3,
            "L_eff_mm": l_eff * 1e3,
            "delta_L_mm": delta_l * 1e3,
            "er_eff": er_eff,
            "Rin_edge_ohm": rin_edge,
            "y0_mm": y0 * 1e3,
            "Wf_mm": wf * 1e3,
            "gap_mm": gap * 1e3,
            "L_feed_ext_mm": l_feed_ext * 1e3,
            "Wg_mm": wg * 1e3,
            "Lg_mm": lg * 1e3,
            "lambda0_mm": lambda0 * 1e3,
            "h_over_l0": h_over_l0,
            "bw_pct": bw_pct,
            "eff_pct": eff_pct,
            "inset_valid": inset_valid,
            "score": score,
        })
    return rows


def compute_best_design(student_id):
    digits = "".join(ch for ch in str(student_id) if ch.isdigit())
    if len(digits) < 2:
        raise ValueError("STUDENT_ID must contain at least 2 numeric digits.")
    last_two = int(digits[-2:])
    f0_ghz = round(2.00 + 0.10 * last_two, 4)
    all_rows = []
    for s in SUBSTRATES:
        all_rows.extend(_design_patch(f0_ghz, s))
    cands = [
        r for r in all_rows
        if r["substrate"] != "FR-4"
        and r["bw_pct"] >= 3.5
        and r["inset_valid"]
        and r["Wf_mm"] <= 0.28 * r["W_mm"]
        and 0.02 <= r["h_over_l0"] <= 0.065
    ]
    if not cands:
        cands = [
            r for r in all_rows
            if r["bw_pct"] >= 3.0
            and r["inset_valid"]
            and r["Wf_mm"] <= 0.32 * r["W_mm"]
            and r["h_over_l0"] <= 0.08
        ]
    if not cands:
        cands = [r for r in all_rows if r["h_over_l0"] <= 0.08 and r["Wf_mm"] <= 0.35 * r["W_mm"]]
        cands.sort(key=lambda r: r["bw_pct"], reverse=True)
    else:
        cands.sort(key=lambda r: r["score"])
    return digits, f0_ghz, cands[0]


def _add_var(oDesign, name, value):
    oDesign.ChangeProperty([
        "NAME:AllTabs",
        [
            "NAME:LocalVariableTab",
            ["NAME:PropServers", "LocalVariables"],
            [
                "NAME:NewProps",
                ["NAME:" + name, "PropType:=", "VariableProp", "UserDef:=", True, "Value:=", value],
            ],
        ],
    ])


def _get_save_dir():
    home = os.path.expanduser("~")
    docs = os.path.join(home, "Documents")
    if os.path.isdir(docs):
        return docs
    if "__file__" in globals():
        return os.path.dirname(os.path.abspath(__file__))
    return os.getcwd()


def run_in_hfss():
    import ScriptEnv
    ScriptEnv.Initialize("Ansoft.ElectronicsDesktop")
    oDesktop.RestoreWindow()

    if "ENTER" in STUDENT_ID or "ENTER" in STUDENT_NAME or len("".join(ch for ch in STUDENT_ID if ch.isdigit())) < 2:
        oDesktop.AddMessage(
            "", "", 2,
            "Open HFSS_Patch_Antenna_Generator.py in Notepad and set STUDENT_ID and STUDENT_NAME on lines 4-5 first."
        )
        return

    id_digits, f0_ghz, d = compute_best_design(STUDENT_ID)
    title_tag = "%s - %s" % (STUDENT_NAME.strip(), id_digits)
    proj_base = "7ENT2079_PatchAntenna_%s" % id_digits
    design_name = "Patch_%s" % id_digits
    f_start = max(0.5, round(f0_ghz * 0.70, 2))
    f_stop = round(f0_ghz * 1.30, 2)
    air_pad = round(d["lambda0_mm"] / 4.0, 2)
    save_dir = _get_save_dir()
    aedt_path = os.path.join(save_dir, proj_base + ".aedt")

    oDesktop.AddMessage(
        "", "", 0,
        "ID %s: f0=%.2f GHz | %s h=%.3f mm | W=%.2f mm, L=%.2f mm, y0=%.2f mm, Wf=%.2f mm | est BW=%.2f%%"
        % (id_digits, f0_ghz, d["substrate"], d["h_mm"], d["W_mm"], d["L_mm"], d["y0_mm"], d["Wf_mm"], d["bw_pct"])
    )

    oProject = oDesktop.NewProject()
    oProject.InsertDesign("HFSS", design_name, "DrivenModal", "")
    oDesign = oProject.SetActiveDesign(design_name)
    oEditor = oDesign.SetActiveEditor("3D Modeler")

    _add_var(oDesign, "f0", "%.4fGHz" % f0_ghz)
    _add_var(oDesign, "W", "%.3fmm" % d["W_mm"])
    _add_var(oDesign, "L", "%.3fmm" % d["L_mm"])
    _add_var(oDesign, "h", "%.3fmm" % d["h_mm"])
    _add_var(oDesign, "y0", "%.3fmm" % d["y0_mm"])
    _add_var(oDesign, "Wf", "%.3fmm" % d["Wf_mm"])
    _add_var(oDesign, "g_notch", "%.3fmm" % d["gap_mm"])
    _add_var(oDesign, "L_feed_ext", "%.3fmm" % d["L_feed_ext_mm"])
    _add_var(oDesign, "Wg", "%.3fmm" % d["Wg_mm"])
    _add_var(oDesign, "Lg", "%.3fmm" % d["Lg_mm"])
    _add_var(oDesign, "t_cu", "0.035mm")
    _add_var(oDesign, "pad_air", "%.2fmm" % air_pad)
    _add_var(oDesign, "patch_y_off", "L_feed_ext/2")

    oDefMgr = oProject.GetDefinitionManager()
    oDefMgr.AddMaterial([
        "NAME:" + d["hfss_mat"],
        "CoordinateSystemType:=", "Cartesian",
        "BulkOrSurfaceType:=", 1,
        ["NAME:PhysicsTypes", "set:=", ["Electromagnetic"]],
        "permittivity:=", "%.4f" % d["er"],
        "dielectric_loss_tangent:=", "%.5f" % d["tan_d"],
    ])

    oEditor.CreateBox(
        [
            "NAME:BoxParameters",
            "XPosition:=", "-Wg/2",
            "YPosition:=", "-Lg/2",
            "ZPosition:=", "0mm",
            "XSize:=", "Wg",
            "YSize:=", "Lg",
            "ZSize:=", "h",
        ],
        [
            "NAME:Attributes",
            "Name:=", "Substrate",
            "MaterialValue:=", "\"%s\"" % d["hfss_mat"],
            "SolveInside:=", True,
            "Color:=", "(200 180 120)",
        ],
    )

    oEditor.CreateRectangle(
        [
            "NAME:RectangleParameters",
            "IsCovered:=", True,
            "XStart:=", "-Wg/2",
            "YStart:=", "-Lg/2",
            "ZStart:=", "0mm",
            "Width:=", "Wg",
            "Height:=", "Lg",
            "WhichAxis:=", "Z",
        ],
        ["NAME:Attributes", "Name:=", "Ground", "MaterialValue:=", "\"copper\"", "SolveInside:=", False],
    )

    oEditor.CreateRectangle(
        [
            "NAME:RectangleParameters",
            "IsCovered:=", True,
            "XStart:=", "-W/2",
            "YStart:=", "-L/2 + patch_y_off",
            "ZStart:=", "h",
            "Width:=", "W",
            "Height:=", "L",
            "WhichAxis:=", "Z",
        ],
        ["NAME:Attributes", "Name:=", "Patch", "MaterialValue:=", "\"copper\"", "SolveInside:=", False],
    )

    oEditor.CreateRectangle(
        [
            "NAME:RectangleParameters",
            "IsCovered:=", True,
            "XStart:=", "-(Wf/2 + g_notch)",
            "YStart:=", "-L/2 + patch_y_off",
            "ZStart:=", "h",
            "Width:=", "Wf + 2*g_notch",
            "Height:=", "y0",
            "WhichAxis:=", "Z",
        ],
        ["NAME:Attributes", "Name:=", "InsetCut", "MaterialValue:=", "\"vacuum\"", "SolveInside:=", True],
    )

    oEditor.Subtract(
        ["NAME:Selections", "Blank Parts:=", "Patch", "Tool Parts:=", "InsetCut"],
        ["NAME:SubtractParameters", "KeepOriginals:=", False],
    )

    oEditor.CreateRectangle(
        [
            "NAME:RectangleParameters",
            "IsCovered:=", True,
            "XStart:=", "-Wf/2",
            "YStart:=", "-Lg/2",
            "ZStart:=", "h",
            "Width:=", "Wf",
            "Height:=", "Lg/2 - L/2 + patch_y_off + y0",
            "WhichAxis:=", "Z",
        ],
        ["NAME:Attributes", "Name:=", "FeedLine", "MaterialValue:=", "\"copper\"", "SolveInside:=", False],
    )

    oEditor.Unite(
        ["NAME:Selections", "Selections:=", "Patch,FeedLine"],
        ["NAME:UniteParameters", "KeepOriginals:=", False],
    )

    oEditor.CreateRectangle(
        [
            "NAME:RectangleParameters",
            "IsCovered:=", True,
            "XStart:=", "-Wf/2",
            "YStart:=", "-Lg/2",
            "ZStart:=", "0mm",
            "Width:=", "h",
            "Height:=", "Wf",
            "WhichAxis:=", "Y",
        ],
        ["NAME:Attributes", "Name:=", "LumpedPortSheet", "MaterialValue:=", "\"vacuum\"", "SolveInside:=", True],
    )

    oEditor.CreateBox(
        [
            "NAME:BoxParameters",
            "XPosition:=", "-(Wg/2 + pad_air)",
            "YPosition:=", "-(Lg/2 + pad_air)",
            "ZPosition:=", "-pad_air",
            "XSize:=", "Wg + 2*pad_air",
            "YSize:=", "Lg + 2*pad_air",
            "ZSize:=", "h + 2*pad_air",
        ],
        [
            "NAME:Attributes",
            "Name:=", "AirBox",
            "MaterialValue:=", "\"air\"",
            "SolveInside:=", True,
            "DisplayWireframe:=", True,
        ],
    )

    oBoundary = oDesign.GetModule("BoundarySetup")
    oBoundary.AssignPerfectE(["NAME:PerfE_Ground", "Objects:=", ["Ground"], "InfGroundPlane:=", False])
    oBoundary.AssignPerfectE(["NAME:PerfE_Patch", "Objects:=", ["Patch"], "InfGroundPlane:=", False])
    oBoundary.AssignRadiation(["NAME:Rad_AirBox", "Objects:=", ["AirBox"], "IsFssReference:=", False, "IsForPML:=", False])
    oBoundary.AssignLumpedPort([
        "NAME:Port1",
        "Objects:=", ["LumpedPortSheet"],
        "RenormalizeAllTerminals:=", True,
        "DoDeembed:=", False,
        [
            "NAME:Modes",
            [
                "NAME:Mode1",
                "ModeNum:=", 1,
                "UseIntLine:=", True,
                [
                    "NAME:IntLine",
                    "Start:=", ["0mm", "-Lg/2", "0mm"],
                    "End:=", ["0mm", "-Lg/2", "h"],
                ],
                "AlignmentGroup:=", 0,
                "CharImp:=", "Zpi",
                "RenormImp:=", "50ohm",
            ],
        ],
        "ShowReporterFilter:=", False,
        "ReporterFilter:=", [True],
        "Impedance:=", "50ohm",
    ])

    oAnalysis = oDesign.GetModule("AnalysisSetup")
    oAnalysis.InsertSetup("HfssDriven", [
        "NAME:Setup1",
        "SolveType:=", "Single",
        "Frequency:=", "%.4fGHz" % f0_ghz,
        "MaxDeltaS:=", 0.02,
        "MaximumPasses:=", 15,
        "MinimumPasses:=", 2,
        "MinimumConvergedPasses:=", 2,
        "PercentRefinement:=", 30,
        "IsEnabled:=", True,
        "BasisOrder:=", 1,
    ])
    oAnalysis.InsertFrequencySweep("Setup1", [
        "NAME:Sweep1",
        "IsEnabled:=", True,
        "RangeType:=", "LinearStep",
        "RangeStart:=", "%.2fGHz" % f_start,
        "RangeEnd:=", "%.2fGHz" % f_stop,
        "RangeStep:=", "0.01GHz",
        "Type:=", "Interpolating",
        "SaveFields:=", False,
        "InterpTolerance:=", 0.5,
        "InterpMaxSolns:=", 250,
        "SetupType:=", "LinearStep",
        "SweepRanges:=", [],
    ])

    oRadField = oDesign.GetModule("RadField")
    oRadField.InsertFarFieldSphereSetup([
        "NAME:FF_Sphere",
        "UseCustomRadiationSurface:=", False,
        "ThetaStart:=", "-180deg",
        "ThetaStop:=", "180deg",
        "ThetaStep:=", "2deg",
        "PhiStart:=", "0deg",
        "PhiStop:=", "360deg",
        "PhiStep:=", "5deg",
        "UseLocalCS:=", False,
    ])

    oProject.SaveAs(aedt_path, True)
    oDesign.Analyze("Setup1")

    oReport = oDesign.GetModule("ReportSetup")
    r_s11 = "S11_dB (%s)" % title_tag
    r_e = "E_plane (%s)" % title_tag
    r_h = "H_plane (%s)" % title_tag
    r_3d = "Gain3D (%s)" % title_tag
    r_pk = "Peak_values (%s)" % title_tag

    oReport.CreateReport(
        r_s11, "Modal Solution Data", "Rectangular Plot", "Setup1 : Sweep1",
        ["Domain:=", "Sweep"], ["Freq:=", ["All"]],
        ["X Component:=", "Freq", "Y Component:=", ["dB(S(1,1))"]], [],
    )
    oReport.CreateReport(
        r_e, "Far Fields", "Radiation Pattern", "Setup1 : LastAdaptive",
        ["Context:=", "FF_Sphere"],
        ["Theta:=", ["All"], "Phi:=", ["90deg"], "Freq:=", ["%.4fGHz" % f0_ghz]],
        ["Ang Component:=", "Theta", "Mag Component:=", ["dB(RealizedGainTotal)", "dB(RealizedGainTheta)", "dB(RealizedGainPhi)"]], [],
    )
    oReport.CreateReport(
        r_h, "Far Fields", "Radiation Pattern", "Setup1 : LastAdaptive",
        ["Context:=", "FF_Sphere"],
        ["Theta:=", ["All"], "Phi:=", ["0deg"], "Freq:=", ["%.4fGHz" % f0_ghz]],
        ["Ang Component:=", "Theta", "Mag Component:=", ["dB(RealizedGainTotal)", "dB(RealizedGainTheta)", "dB(RealizedGainPhi)"]], [],
    )
    oReport.CreateReport(
        r_3d, "Far Fields", "3D Polar Plot", "Setup1 : LastAdaptive",
        ["Context:=", "FF_Sphere"],
        ["Phi:=", ["All"], "Theta:=", ["All"], "Freq:=", ["%.4fGHz" % f0_ghz]],
        ["Phi Component:=", "Phi", "Theta Component:=", "Theta", "Mag Component:=", ["dB(RealizedGainTotal)"]], [],
    )
    try:
        oReport.CreateReport(
            r_pk, "Far Fields", "Data Table", "Setup1 : LastAdaptive",
            ["Context:=", "FF_Sphere"],
            ["Freq:=", ["%.4fGHz" % f0_ghz]],
            ["X Component:=", "Freq", "Y Component:=", ["dB(PeakDirectivity)", "dB(PeakRealizedGain)", "RadiationEfficiency"]], [],
        )
    except Exception as exc:
        oDesktop.AddMessage("", "", 1, "Peak table note (use Results -> Create Far Fields Report -> Data Table if needed): %s" % exc)

    try:
        oReport.ExportToFile(r_s11, os.path.join(save_dir, proj_base + "_S11.csv"))
    except Exception as exc:
        oDesktop.AddMessage("", "", 1, "S11 CSV auto-export skipped (right-click S11_dB -> Export): %s" % exc)
    try:
        oReport.ExportToFile(r_pk, os.path.join(save_dir, proj_base + "_Peak.csv"))
    except Exception as exc:
        oDesktop.AddMessage("", "", 1, "Peak CSV auto-export skipped (right-click Peak_values -> Export): %s" % exc)

    oProject.Save()
    oDesktop.AddMessage("", "", 0, "ID %s: finished -> saved %s" % (id_digits, aedt_path))


if __name__ == "__main__":
    if "ScriptEnv" in globals() or "oDesktop" in globals():
        run_in_hfss()
    else:
        try:
            import ScriptEnv  # noqa: F401
            run_in_hfss()
        except ImportError:
            print("This script runs inside Ansys Electronics Desktop (HFSS): Tools -> Run Script.")
