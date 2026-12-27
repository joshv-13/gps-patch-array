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
    oProject.Save()
    oDesign.Analyze("Setup1")
    L("solved")
    oSol = oDesign.GetModule("Solutions"); oRep = oDesign.GetModule("ReportSetup")
    def rep(name, kind, sol, ctx, fam, x, ys):
        oRep.CreateReport(name, kind, "Data Table", sol, ctx, fam, ["X Component:=", x, "Y Component:=", ys], [])
        oRep.ExportToFile(name, D + "/" + name + ".csv")
    S = []
    for i in "1234":
        for j in "1234":
            S += ["re(S(%s,%s))" % (i, j), "im(S(%s,%s))" % (i, j)]
    if job.get("sweep"): rep("sparam", "Modal Solution Data", "Setup1 : Sweep", ["Domain:=", "Sweep"], ["Freq:=", ["All"]], "Freq", S)
    rep("sparam0", "Modal Solution Data", "Setup1 : LastAdaptive", [], ["Freq:=", ["All"]], "Freq", S)
    for p in "1234":
        a = [["IncludePortPostProcessing:=", True, "SpecifySystemPower:=", False]]
        for q in "1234":
            a.append(["Name:=", q + ":1", "Magnitude:=", "1W" if q == p else "0W", "Phase:=", "0deg"])
        oSol.EditSources(a)
        E = ["re(rERHCP)", "im(rERHCP)", "re(rELHCP)", "im(rELHCP)"]
        for n, e in zip(("Rr", "Ri", "Lr", "Li"), E):
            rep("p%s_%s" % (p, n), "Far Fields", "Setup1 : LastAdaptive", ["Context:=", "Infinite Sphere1"],
                ["Theta:=", ["All"], "Phi:=", ["All"], "Freq:=", ["1.575GHz"]], "Theta", [e])
        if job.get("sweep"): rep("z%s" % p, "Far Fields", "Setup1 : Sweep", ["Context:=", "Infinite Sphere1"],
            ["Freq:=", ["All"], "Theta:=", ["0deg"], "Phi:=", ["0deg"]], "Freq", E)
    L("DONE")
except:
    L(traceback.format_exc())
log.close()
