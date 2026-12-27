# Runs inside HFSS. Reads job.json next to the case project: set variables, solve, export.
import json, traceback
D = "@DIR@"
log = open(D + "/log.txt", "w")
def L(m):
    log.write(str(m) + "\n"); log.flush()
try:
    job = json.load(open(D + "/job.json"))
    oProject = oDesktop.OpenProject(D + "/Array_Box.aedt")
    oDesign = oProject.SetActiveDesign("HFSSDesign1")
    for k, v in job["vars"].items():
        oDesign.ChangeProperty(["NAME:AllTabs", ["NAME:LocalVariableTab", ["NAME:PropServers", "LocalVariables"],
            ["NAME:ChangedProps", ["NAME:" + k, "Value:=", "%.5fmm" % v]]]])
        L("%s = %s" % (k, oDesign.GetVariableValue(k)))
    # "driven" adds ports 5-8 on the second probe of each patch (needs array_with_probe.aedt)
    probe, ports = job.get("probe", "as drawn"), "1234"
    if probe == "driven":
        oEd = oDesign.SetActiveEditor("3D Modeler")
        v = job["vars"]; c = (v["patch_l"] + v["element_spacing"]) / 2
        patch = {"": (-c, -c), "_1": (c, -c), "_1_1": (c, c), "_2": (-c, c)}       # same patch order as ports 1-4
        ports = "12345678"; oB = oDesign.GetModule("BoundarySetup"); z = "-50.035mm"
        for n, s in zip("5678", ("", "_1", "_1_1", "_2")):
            x, y = patch[s][0] + v["x_feed"], patch[s][1]
            face = oEd.GetFaceByPosition(["NAME:FaceParameters", "BodyName:=", "Cylinder9" + s,
                "XPosition:=", "%.5fmm" % x, "YPosition:=", "%.5fmm" % (y + 0.65), "ZPosition:=", z])
            oB.AssignWavePort(["NAME:" + n, "Faces:=", [int(face)], "NumModes:=", 1, "UseLineModeAlignment:=", False,
                "DoDeembed:=", True, "DeembedDist:=", "50mm", "RenormalizeAllTerminals:=", True,
                ["NAME:Modes", ["NAME:Mode1", "ModeNum:=", 1, "UseIntLine:=", True,
                    ["NAME:IntLine", "Start:=", ["%.5fmm" % x, "%.5fmm" % (y + 0.3), z], "End:=", ["%.5fmm" % x, "%.5fmm" % (y + 1), z]],
                    "AlignmentGroup:=", 0, "CharImp:=", "Zpi", "RenormImp:=", "50ohm"]],
                "ShowReporterFilter:=", False, "ReporterFilter:=", [True], "UseAnalyticAlignment:=", False])
            L("port %s on face %s of Cylinder9%s" % (n, face, s))
    oProject.Save()
    if job.get("setup_only"):
        L("valid = %s, ports = %s" % (oDesign.ValidateDesign(), oDesign.GetModule("BoundarySetup").GetExcitations()))
        raise SystemExit
    oDesign.Analyze("Setup1")
    L("solved")
    oSol = oDesign.GetModule("Solutions"); oRep = oDesign.GetModule("ReportSetup")
    def rep(name, kind, sol, ctx, fam, x, ys):
        oRep.CreateReport(name, kind, "Data Table", sol, ctx, fam, ["X Component:=", x, "Y Component:=", ys], [])
        oRep.ExportToFile(name, D + "/" + name + ".csv")
    S = []
    for i in ports:
        for j in ports:
            S += ["re(S(%s,%s))" % (i, j), "im(S(%s,%s))" % (i, j)]
    if job.get("sweep"): rep("sparam", "Modal Solution Data", "Setup1 : Sweep", ["Domain:=", "Sweep"], ["Freq:=", ["All"]], "Freq", S)
    rep("sparam0", "Modal Solution Data", "Setup1 : LastAdaptive", [], ["Freq:=", ["All"]], "Freq", S)
    for p in ports:
        a = [["IncludePortPostProcessing:=", True, "SpecifySystemPower:=", False]]
        for q in ports:
            a.append(["Name:=", q + ":1", "Magnitude:=", "1W" if q == p else "0W", "Phase:=", "0deg"])
        oSol.EditSources(a)
        E = ["re(rERHCP)", "im(rERHCP)", "re(rELHCP)", "im(rELHCP)"]
        for n, e in zip(("Rr", "Ri", "Lr", "Li"), E):
            rep("p%s_%s" % (p, n), "Far Fields", "Setup1 : LastAdaptive", ["Context:=", "Infinite Sphere1"],
                ["Theta:=", ["All"], "Phi:=", ["All"], "Freq:=", ["1.575GHz"]], "Theta", [e])
        if job.get("sweep"): rep("z%s" % p, "Far Fields", "Setup1 : Sweep", ["Context:=", "Infinite Sphere1"],
            ["Freq:=", ["All"], "Theta:=", ["0deg"], "Phi:=", ["0deg"]], "Freq", E)
    L("DONE")
except SystemExit:
    L("DONE")
except:
    L(traceback.format_exc())
log.close()
