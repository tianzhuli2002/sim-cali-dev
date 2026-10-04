"""Numerical checks against the actual compiled Calibrator library."""
import argparse
import math
from pathlib import Path

import ROOT


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--library', type=Path, required=True)
    args = parser.parse_args()
    if not args.library.is_file() or ROOT.gSystem.Load(str(args.library.resolve())) < 0:
        raise OSError(f'Cannot load required Calibrator library {args.library}')
    ROOT.gInterpreter.AddIncludePath(str(Path(__file__).resolve().parents[1]))
    ROOT.gInterpreter.Declare('#include "Calibrator/Variables.h"')
    jets = ROOT.std.vector('ROOT::Math::PtEtaPhiEVector')()
    for pt, phi in ((40000, 0), (40000, math.pi), (30000, math.pi/2)):
        jets.push_back(ROOT.Math.PtEtaPhiEVector(pt, 0, phi, pt))
    variables = ROOT.CommonVariables
    assert math.isclose(variables.wPairMassFromIndices(jets, 0, 1), 80, abs_tol=1e-5)
    assert math.isclose(variables.wPairMassFromIndices(jets, 1, 0), 80, abs_tol=1e-5)
    assert math.isfinite(variables.wPairMassFromIndices(jets, 0, 1))
    assert math.isclose(variables.hadronicTopMassFromIndices(jets, 2, 0, 1), math.sqrt(110**2-30**2), rel_tol=1e-6)
    for i, j in ((-1, 1), (0, 3), (0, 0)):
        assert variables.wPairMassFromIndices(jets, i, j) == -1
    for b in (-1, 0, 1, 3):
        assert variables.hadronicTopMassFromIndices(jets, b, 0, 1) == -1
    assert variables.wMassDistance(-1) == -1
    assert variables.topMassDistance(float('nan')) == -1
    assert math.isclose(variables.wMassDistance(80.379), 0, abs_tol=1e-5)
    assert math.isclose(variables.topMassDistance(172.5), 0, abs_tol=1e-5)
    assert math.isclose(variables.mult3(.5, .8, .9), .36, rel_tol=1e-6)
    masses = ROOT.std.vector('float')()
    for value in (1000, 3000, 0, float('nan')): masses.push_back(value)
    getter = variables.svMassFromIndexStoredInColumn()
    assert getter(masses, 0) == 1000
    for index in (-1, 2, 3, 4): assert getter(masses, index) == -1000
    assert ROOT.MuonVariables.averageLightJetsSVMass(masses, 0, 1) == 2000
    indices=ROOT.std.vector('int')();indices.push_back(1);indices.push_back(0)
    pts=ROOT.std.vector('float')();pts.push_back(60000);pts.push_back(30000)
    w1=variables.getHyPERW1Index(indices,pts);w2=variables.getHyPERW2Index(indices,pts)
    assert (w1,w2)==(0,1)
    assert getter(masses,w1)==1000 and getter(masses,w2)==3000
    probability=ROOT.std.vector('float')();probability.push_back(.2);probability.push_back(.8)
    assert math.isclose(variables.gn2ProbabilityAtIndex(probability,w1),.2,rel_tol=1e-6)
    assert math.isclose(variables.gn2ProbabilityAtIndex(probability,w2),.8,rel_tol=1e-6)
    for values,expected in [([1000,3000],2000),([1000,0],11000),([0,3000],23000),([0,0],-1000)]:
        vector=ROOT.std.vector('float')();[vector.push_back(x) for x in values]
        assert ROOT.MuonVariables.averageLightJetsSVMass(vector,0,1)==expected
    # Existing score product propagates invalid/nonfinite input; production
    # sources must be finite. No new score repair or physics redefinition.
    assert not math.isfinite(variables.mult3(float('nan'),.8,.9))
    print('PASS: compiled masses, GeV units, invalid indices, SV sentinels, score product')


if __name__ == '__main__': main()
