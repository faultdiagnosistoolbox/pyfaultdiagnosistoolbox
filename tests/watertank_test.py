import subprocess
import sys

import numpy as np

# Initial model exploration
from watertank_model import model

msos = model.MSO()
mtes = model.MTES()

I_mixed = model.IsolabilityAnalysis()
I_der = model.IsolabilityAnalysis(causality="der")
I_int = model.IsolabilityAnalysis(causality="int")

ts = [0, 1, 5, 10, 13]
red = [1, 1, 5, 1, 0]
FSM = model.FSM([msos[ti] for ti in ts])


def test_define_model():
    assert model

    dm = model.GetDMParts()
    assert dm.M0 == []
    assert dm.Mm.row == []
    assert dm.Mm.col == []
    assert np.all(dm.Mp.row == np.array([0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10]))
    assert np.all(dm.Mp.col == np.array([0, 1, 2, 3, 4, 5, 6]))


def test_isolability_analysis():
    assert np.all(np.abs((I_mixed - np.eye(6))) < 1e-10)
    assert np.all(np.abs((I_der - np.eye(6))) < 1e-10)
    assert np.all(np.abs((I_int - np.eye(6))) < 1e-10)


def test_mso():
    oi_mso = np.array([model.IsObservable(mi) for mi in msos])
    li_mso = np.array([model.IsLowIndex(mi) for mi in msos])
    oi_mtes = np.array([model.IsObservable(mi) for mi in mtes])
    li_mtes = np.array([model.IsLowIndex(mi) for mi in mtes])

    assert len(msos) == 17
    assert len(mtes) == 10
    assert np.sum(oi_mso) == 17
    assert np.sum(oi_mtes) == 10
    assert np.sum(li_mtes) == 8
    assert np.sum(li_mso) == 15


def test_fsm():
    assert np.all(
        np.array(FSM)
        == np.array(
            [[1, 0, 0, 0, 1, 0], [0, 1, 1, 0, 0, 0], [0, 1, 0, 1, 1, 0], [0, 1, 0, 0, 0, 1], [1, 0, 1, 1, 0, 1]]
        )
    )

    assert np.all(I_mixed == model.IsolabilityAnalysisArrs([msos[ti] for ti in ts]))


def test_codegen(tmp_path, monkeypatch):
    # Generate and compile in a per-test temporary directory, so the test works
    # from any working directory and leaves no generated files behind.
    monkeypatch.chdir(tmp_path)

    for k, (test, redIdx) in enumerate(zip(ts, red)):
        mso = msos[test]
        red_k = mso[redIdx]
        m0 = [e for e in mso if e != red_k]
        resName = f"r{k + 1}"
        Gamma = model.Matching(m0)
        print(f"Generating code for {resName} ...", end="")
        model.SeqResGen(Gamma, red_k, resName, language="C", batch=True)

    for k, _ in enumerate(zip(ts, red)):
        resName = f"r{k + 1}"
        print(f"Compiling residual generator: {resName} ... ")
        # Use the interpreter running the tests, not whatever "python" is on PATH
        result = subprocess.run(
            [sys.executable, f"{resName}_setup.py", "build_ext", "--inplace"],
            capture_output=True,
            text=True,
        )
        assert result.returncode == 0, f"Compilation of {resName} failed:\n{result.stdout}\n{result.stderr}"
