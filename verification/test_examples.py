"""Run the two documented examples in fresh interpreters and compare exact answers."""
from fractions import Fraction
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent


def example(folder, *flags):
    text = (folder / "README.md").read_text(encoding="utf-8")
    _, snippet = text.split("~~~python\n")
    source, _ = snippet.split("\n~~~", 1)
    env = dict(os.environ, PYTHONNOUSERSITE="1")
    for name in ("P", "BG", "PYTHONPATH", "PYTHONOPTIMIZE"):
        env.pop(name, None)
    result = subprocess.run(
        [sys.executable, "-B", *flags, "-"], cwd=folder, env=env,
        input=source, text=True, stdout=subprocess.PIPE, check=True,
    )
    return tuple(map(Fraction, result.stdout.split()))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable Python assertions to run the example checks.")
    term, total = example(ROOT / "action", "-S")
    g8, r3g2, r2g4, original = example(HERE)
    assert term == Fraction(-17, 4)
    assert g8 == Fraction(-41, 43008)
    assert (r3g2, r2g4) == (Fraction(-68, 9), Fraction(901, 4))
    assert total == original == Fraction(205576867716306859147799, 694963540129449600)
    print("Both guide examples agree on the density:", total)
