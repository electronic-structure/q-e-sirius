#!/usr/bin/env python3
"""Check that pw.x stops for input options which SIRIUS doesn't support.

usage: run.py [-j N] <command to run pw.x with one rank>
No SCF is done: rejected inputs stop in iosys, accepted ones use nstep=0 (dry run).
Each case lists the options which must be reported: no more, no less.
"""
import argparse
import pathlib
import re
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor

CI = pathlib.Path(__file__).resolve().parent.parent

SI = {
    "pseudo": CI / "Si_koopmans/pseudo",
    "system": {"ibrav": 2, "celldm(1)": 10.2, "nat": 2, "ntyp": 1, "ecutwfc": 12},
    "cards": "ATOMIC_SPECIES\nSi 28.0 Si.upf\n"
             "ATOMIC_POSITIONS alat\nSi 0 0 0\nSi 0.25 0.25 0.25\n",
}
FEO = {
    "pseudo": CI / "FeO",
    "system": {"ibrav": 2, "celldm(1)": 8.2, "nat": 2, "ntyp": 2, "ecutwfc": 12,
               "nspin": 2, "starting_magnetization(1)": 0.5,
               "occupations": "'smearing'", "degauss": 0.01},
    "cards": "ATOMIC_SPECIES\nFe 55.8 Fe.upf\nO 16.0 O.upf\n"
             "ATOMIC_POSITIONS alat\nFe 0 0 0\nO 0.5 0 0\n",
}
SMEAR = {"occupations": "'smearing'", "degauss": 0.01}
LSDA = {**SMEAR, "nspin": 2, "starting_magnetization(1)": 0.5}
NC = {"nspin": 4, "starting_magnetization(1)": 0.5}
AUTO = "K_POINTS automatic\n2 2 2 0 0 0\n"
U = "HUBBARD ortho-atomic\nU Fe-3d 4.0\n"


def case(name, expect=(), base=SI, system={}, control={}, electrons={}, cards="", kpoints=AUTO,
         args=()):
    return dict(name=name, expect=expect, base=base, system=system, control=control,
                electrons=electrons, cards=cards, kpoints=kpoints, args=args)


FORCE = {"tprnfor": ".true."}
CASES = [
    # accepted
    case("fixed"),
    case("smearing", system=SMEAR),
    case("lsda", system=LSDA),
    case("noncollinear", system={**NC, **SMEAR}),
    case("gamma", kpoints="K_POINTS gamma\n"),
    case("lda", system={"input_dft": "'pz'"}),
    case("pbesol", system={"input_dft": "'pbesol'"}),
    case("pw91", system={"input_dft": "'pw91'"}),
    case("2D_energy", system={"assume_isolated": "'2D'"}),
    case("U", base=FEO, cards=U),
    case("U_J0", base=FEO, cards=U + "J0 Fe-3d 1.0\n"),
    case("U_V", base=FEO, cards=U + "V Fe-3d O-2p 1 2 1.0\n"),
    case("warning_only", electrons={"mixing_mode": "'local-TF'", "diagonalization": "'cg'"}),
    case("use_qe_scf", system={"tot_charge": 1, **SMEAR}, args=("-use_qe_scf",)),
    # occupations
    case("tot_charge", ["tot_charge"], system={"tot_charge": 1, **SMEAR}),
    case("tot_magnetization", ["tot_magnetization"], system={**LSDA, "tot_magnetization": 0}),
    case("tetrahedra", ["occupations='tetrahedra*'"], system={"occupations": "'tetrahedra_opt'"}),
    case("fixed_empty_bands", ["occupations='fixed'"], system={"nbnd": 8}),
    case("fixed_lsda", ["tot_magnetization", "occupations='fixed'"],
         system={"nspin": 2, "tot_magnetization": 0}),
    case("from_input", ["occupations='from_input'"],
         system={"occupations": "'from_input'", "nbnd": 4}, cards="OCCUPATIONS\n2 2 2 2\n"),
    # potential
    case("tefield", ["tefield/dipfield"],
         system={"edir": 3, "eamp": 0.001, "emaxpos": 0.5, "eopreg": 0.1},
         control={"tefield": ".true."}),
    case("lelfield", ["lelfield"], control={"lelfield": ".true."}),
    case("mt", ["assume_isolated='martyna-tuckerman'"], system={"assume_isolated": "'mt'"}),
    case("mp", ["assume_isolated='makov-payne'"], system={"assume_isolated": "'mp'"}),
    case("2D_forces", ["assume_isolated='esm'/'2D'"], system={"assume_isolated": "'2D'"},
         control=FORCE),
    case("b_field", ["constrained_magnetization/B_field"], system={**LSDA, "B_field(3)": 0.01}),
    case("constrained", ["constrained_magnetization/B_field"],
         system={**LSDA, "constrained_magnetization": "'atomic'", "lambda": 1}),
    case("sic", ["sic_gamma"], system={**LSDA, "sic_gamma": 0.5, "pol_type": "'e'"}),
    case("scissor", ["sci_vb/sci_cb"], system={**LSDA, "sci_cb": 0.5}),
    case("qcutz", ["qcutz"], system={"qcutz": 10, "ecfixed": 10, "q2sigma": 1}),
    case("atomic_forces", ["ATOMIC_FORCES"], control=FORCE,
         cards="ATOMIC_FORCES\nSi 0 0 0.01\nSi 0 0 -0.01\n"),
    # dispersion
    case("d3", ["vdw_corr='grimme-d3'"], system={"input_dft": "'pbe'", "vdw_corr": "'grimme-d3'"}),
    case("d2", ["vdw_corr='grimme-d2'"], system={"vdw_corr": "'grimme-d2'"}),
    case("xdm", ["vdw_corr='xdm'"], system={"vdw_corr": "'xdm'"}),
    case("ts", ["vdw_corr='ts'/'mbd'"], system={"vdw_corr": "'TS'"}),
    # XC
    case("pbe0", ["XC functional"], system={"input_dft": "'pbe0'"}),
    case("scan", ["XC functional"], system={"input_dft": "'tpss'"}),
    case("revpbe", ["XC functional"], system={"input_dft": "'revpbe'"}),
    case("blyp", ["XC functional"], system={"input_dft": "'blyp'"}),
    case("pbe_nonlocal", ["XC functional"], system={"input_dft": "'sla+pw+pbx+pbc+vv10'"}),
    # Hubbard
    case("U_gamma", ["HUBBARD with K_POINTS gamma"], base=FEO, cards=U,
         kpoints="K_POINTS gamma\n"),
    case("U_noncollinear", ["HUBBARD with noncolin"], base=FEO, cards=U, system={"nspin": 4}),
    case("U_J", ["HUBBARD J"], base=FEO, cards=U + "J Fe-3d 1.0\n"),
    case("J0_only", ["HUBBARD J0/ALPHA/B without U"], base=FEO,
         cards="HUBBARD ortho-atomic\nJ0 Fe-3d 1.0\n"),
    case("V_J0", ["HUBBARD J0/ALPHA/B with V"], base=FEO,
         cards=U + "J0 Fe-3d 1.0\nV Fe-3d O-2p 1 2 1.0\n"),
    case("U_pseudo", ["HUBBARD projectors"], base=FEO, cards=U.replace("ortho-atomic", "pseudo")),
    # all options are reported in one run
    case("several", ["tot_charge", "vdw_corr='grimme-d3'", "assume_isolated='martyna-tuckerman'"],
         system={**SMEAR, "input_dft": "'pbe'", "tot_charge": 1, "vdw_corr": "'grimme-d3'", "assume_isolated": "'mt'"}),
]


def namelist(name, values):
    return "&%s\n%s/\n" % (name, "".join(f"  {k} = {v}\n" for k, v in values.items()))


def run(c, cmd):
    base = c["base"]
    with tempfile.TemporaryDirectory() as d:
        control = {"calculation": "'scf'", "nstep": 0, "outdir": f"'{d}'",
                   "pseudo_dir": f"'{base['pseudo']}'", **c["control"]}
        inp = pathlib.Path(d) / "pw.in"
        inp.write_text(namelist("control", control)
                       + namelist("system", {**base["system"], **c["system"]})
                       + namelist("electrons", c["electrons"])
                       + base["cards"] + c["kpoints"] + c["cards"])
        p = subprocess.run([*cmd, "-i", str(inp), *c["args"]], cwd=d, text=True, timeout=300,
                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    found = re.findall(r"SIRIUS: unsupported option (.*?): ", p.stdout)
    expect = list(c["expect"])
    ok = len(found) == len(expect) and all(f.startswith(e) for f, e in zip(sorted(found), sorted(expect)))
    if expect:
        ok = ok and "check_sirius_input" in p.stdout and p.returncode != 0
    else:
        ok = ok and "Estimated max dynamical RAM" in p.stdout
    if c["name"] == "warning_only":
        ok = ok and p.stdout.count("is ignored by SIRIUS") == 2
    return ok, found, p.stdout


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("-j", type=int, default=1, help="number of cases at the same time")
    parser.add_argument("cmd", nargs=argparse.REMAINDER)
    a = parser.parse_args()
    with ThreadPoolExecutor(a.j) as pool:
        results = list(pool.map(lambda c: run(c, a.cmd), CASES))
    failed = 0
    for c, (ok, found, out) in zip(CASES, results):
        print("ok    " if ok else "FAILED", c["name"], found)
        if not ok:
            failed += 1
            print("  expected", c["expect"], "\n  | " + "\n  | ".join(out.splitlines()[-25:]))
    print(f"{len(CASES) - failed} of {len(CASES)} passed")
    sys.exit(failed != 0)


if __name__ == "__main__":
    main()
