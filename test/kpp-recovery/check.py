"""Local Classic retry regression. Optionally pass frozen KPP .series files."""
import hashlib
import math
import os
from pathlib import Path
import shlex
import subprocess
import struct
import sys
import tempfile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
BASE = '19ffd90ff9cae4037fb76950171186d407e99ba7'
SRC = 'GeosCore/fullchem_mod.F90'
FLAGS = ['-O0', '-fdefault-real-8', '-fdefault-double-8', '-ffree-line-length-none',
         '-fno-align-commons', '-ffp-contract=off', '-fcheck=bounds', '-fopenmp']
FLAGS += shlex.split(os.environ.get('FFLAGS', ''))


def fragment(text):
    start = text.index('       IF ( IERR < 0 ) THEN', text.index('! Try another time if it failed'))
    stop = text.index('          IF ( IERR < 0 ) THEN', text.index('! Exit ', text.index('! Update rates again', start)))
    return text[start:stop] + '       ENDIF\n'


def run(cwd, *args, data=None):
    return subprocess.run(args, input=data, cwd=cwd, check=True, text=True,
                          stdout=subprocess.PIPE).stdout


def build(d):
    base = run(ROOT, 'git', 'show', BASE + ':' + SRC)
    new = (ROOT / SRC).read_text()
    names = 'Precision Parameters Monitor Global Initialize Util Function JacobianSP Jacobian LinearAlgebra Integrator'
    kpp = ROOT / 'KPP/fullchem'
    files = [kpp / f'gckpp_{n}.F90' for n in names.split()]
    # Refuse a moving baseline if the shared mechanism has been edited.
    for path in [*files, kpp / 'commonIncludeVars.H']:
        pin = BASE + ':' + str(path.relative_to(ROOT))
        if path.read_bytes() != subprocess.check_output(['git', 'show', pin], cwd=ROOT):
            raise RuntimeError(f'KPP source differs from the baseline: {path}')
    # All samples provide frozen rates, so in-integrator updates must never run.
    files.insert(-1, HERE / 'rates.F90')
    run(d, 'gfortran', *FLAGS, '-I', kpp, '-c', *files)
    for name, source in [('main', base), ('candidate', new)]:
        (d / 'retry.inc').write_text(fragment(source))
        run(d, 'gfortran', *FLAGS, '-DMODEL_CLASSIC', '-I', d,
            HERE / 'replay.F90', *sorted(d.glob('*.o')), '-o', name)


def simulate(d, name, data, mode=0):
    log = run(d, d / name, str(mode), data=data)
    rows = [t for t in map(str.split, log.splitlines()) if t and t[0] == 'OUT']
    assert len(rows) == int(data.splitlines()[0])
    return rows, (d / 'result.bin').read_bytes()


def smoke():
    # Simple decay via fullchem reaction 825. No external data needed.
    y = [0.] * 362
    y[351] = 10000.
    k = [0.] * 1067
    k[824] = 0.005
    return '1\nsmoke 300\n1 0 7 0 0 0 1 0 0 0 0 0 0 349 -1 0 0 0 0 0\n' + ''.join(
        ' '.join(map(str, a)) + '\n' for a in [y, [0.01] * 359, k])


def reference(n):
    # x = HOBr, y = BrSALA, z = HBr. z decays at rate l. Only reaction
    # 819 consumes x and y, so y-x = d-z. Solve the linear ODE for 1/x.
    x0, y0, z0, b0 = 1335800., 118360., 1217200., 50614.
    k, l, end = 2.6313e-6, .01193, 1200.
    d = y0 - x0 + z0

    def g(t):
        return k * (d * t + z0 * math.expm1(-l * t) / l)

    step = end / n
    ge = g(end)
    integral = step / 3 * math.fsum(
        (1 if i in (0, n) else 4 if i % 2 else 2) * math.exp(ge - g(i * step))
        for i in range(n + 1))
    z = z0 * math.exp(-l * end)
    x = 1 / (math.exp(ge) / x0 + k * integral)
    return {323: x, 350: x + d - z, 352: z, 156: b0 + x0 - x}


def double_underflow(d):
    # Isolate 819 (HOBr + BrSALA -> Br2) and 825 (HBr -> BrSALA).
    # Synthetic initial conditions selected to fail both ordinary attempts.
    y, k, a = [0.] * 362, [0.] * 1067, [.01] * 359
    y[322], y[349], y[351], y[155] = 1335800., 118360., 1217200., 50614.
    k[818], k[824] = 2.6313e-6, .01193
    for i in (11, 12, 14, 15, 16, 20, 21, 25, 26, 32, 33, 34, 35, 36,
              37, 38, 39, 40, 41, 42, 43, 44, 45):
        a[i - 1] = 1.e25  # Passive species in this fullchem configuration.
    data = '1\ndouble 900\n1 0 7 0 0 0 1 0 0 0 0 0 0 349 -1 0 0 0 0 0\n' + ''.join(
        ' '.join(map(str, v)) + '\n' for v in (y, a, k))
    for name, expected in [('main', ['2', '-7']), ('candidate', ['3', '1'])]:
        log = run(d, d / name, '0', data=data)  # No injected failures.
        assert log.count('Step size too small') == 2, log
        row, = [line.split() for line in log.splitlines() if line.strip().startswith('OUT ')]
        assert row[2:4] == expected, log
    assert float(row[4]) == 10 and float(row[5]) == 1200
    result = (d / 'result.bin').read_bytes()
    direct, capped = simulate(d, 'candidate', data, 17)
    assert direct[0][2:4] == ['1', '1']
    assert result[:382 * 8] == capped[:382 * 8]
    c = struct.unpack_from('=362d', result)
    assert all(math.isfinite(v) and v >= 0 for v in c)
    coarse, fine = reference(2048), reference(4096)
    assert all(abs(coarse[i] - v) < 1.e-8 for i, v in fine.items())
    peak = max(abs(c[i-1] - v) / (.01 + .005 * v) for i, v in fine.items())
    assert peak < .05, peak
    bromine = lambda values: values[322] + values[349] + values[351] + 2 * values[155]
    assert math.isclose(bromine(c), bromine(y), rel_tol=1.e-12)
    print('Synthetic double underflow recovered, peak scaled error', peak)


def check(d):
    build(d)
    double_underflow(d)
    samples = [smoke()] + [Path(f).read_text() for f in sys.argv[1:]]
    for data in samples:
        rows, baseline = simulate(d, 'main', data)
        result, trial = simulate(d, 'candidate', data)
        assert rows == result and baseline == trial
        assert all(int(r[3]) == 1 and float(r[5]) == 1200 for r in rows)
        print(len(rows), 'matched including', sum(r[2]=='2' for r in rows),
              'retries, SHA256', hashlib.sha256(trial).hexdigest())
        # Force the recovery on the isolated, single-state fixtures.
        # Compare all concentrations and RSTATE, including the next step.
        if len(rows) == 1:
            forced, recovered = simulate(d, 'candidate', data, 1)
            direct, reference = simulate(d, 'candidate', data, 17)
            assert forced[0][2:4] == ['3', '1'] and direct[0][2:4] == ['1', '1']
            length = (362 + 20) * 8
            assert recovered[:length] == reference[:length]
    for mode in range(1, 17):
        row = simulate(d, 'candidate', samples[0], mode)[0][0]
        calls, status = map(int, row[2:4])
        if mode in (2, 3, 7, 8, 9, 10, 13, 14, 15):
            assert calls == 2 and status < 0, row
        else:
            assert calls == 3 and float(row[4]) == 10, row
            assert status == {1: 1, 4: -7}.get(mode, -999), row
    # A recovered box must not leak its step cap into the next call.
    pair = '2\n' + samples[0].split('\n', 1)[1] * 2
    _, baseline = simulate(d, 'main', samples[0])
    rows, trial = simulate(d, 'candidate', pair, 1)
    assert rows[1][2:4] == ['1', '1'] and trial.endswith(baseline)
    print('16 injected tests and subsequent clean cell passed')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with Python assertions enabled')
    (ROOT / 'build').mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(dir=ROOT / 'build') as tmp:
        check(Path(tmp))
