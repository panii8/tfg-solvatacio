# SolvAtom

Application that predicts the solvation free energy (Δ*G*<sub>solv</sub>) of a neutral molecule in
a solvent, using an already trained atomistic neural network. It trains nothing.

## How it works

Each atom is described by numbers that do not change when the molecule is rotated
or moved (the Kocer, Mason and Erturk descriptor) plus the solvent data. The
network gives one contribution per atom, and their sum is Δ*G*<sub>solv</sub>.

| | |
|---|---|
| Data | Acree, Truhlar and Mobley databases (6,350 rows) |
| Solvents | 116 |
| Columns per atom | 160 |
| Network | Two hidden layers (64 and 32 nodes), ReLU |
| Test RMSE | 0.437 kcal/mol (water: 1.017) |

## Installation

Python 3.10 or newer is required. On Windows, tick "Add python.exe to PATH" when
installing it.

```
git clone https://github.com/panii8/tfg-solvatacio.git
cd tfg-solvatacio
python -m pip install -r requirements.txt
```

You can also download it with the "Code", "Download ZIP" button.

Check:

```
python tfg_predict.py example.gjf
```

It should give -11.840 and -6.746 kcal/mol, as in `example.out`. This means the
installation is correct, not that these are the experimental values.

On Linux or Mac, type `python3` instead of `python`.

## Window

Double-click `tfg_window.pyw`, or run `python tfg_window.pyw`.

1. Paste the geometry or open a file.
2. Choose the solvent. With a full input (with `#` lines), the list shows the
   solvent written in the text. Choosing another one writes it on every `#` line.
3. Press "Calculate".

## Command line

```
python tfg_predict.py input.gjf --atoms
python tfg_predict.py --solvents
```

The output goes to the screen and to a `.out` file next to the input. `--atoms`
adds the contribution of each atom.

## Input format

Gaussian style, coordinates in Å:

```
# solvent=water

molecule name

0 1
C   0.000   0.000   0.000
...

--Link1--
```

`--Link1--` separates one molecule from the next. `# SCRF=(SMD,Solvent=Water)`
works too.

## Limits

- Neutral molecules only.
- The model ignores spin: for radicals it warns that the result is not reliable.
- It also warns about elements not seen in training.
- Water has the largest error.

## Files

| File | What it is |
|---|---|
| `tfg_predict.py` | The program, command line |
| `tfg_window.pyw` | The window |
| `model_final.pkl` | The trained model: network, scaling and solvents |
| `example.gjf`, `example.out` | Example input and expected output |
| `udg_logo.png`, `udg_logo_72.png` | The window logos |

`model_final.pkl` is a pickle, which can run code when opened. Only use the one
from this repository.

## References

E. Paniagua, *Bachelor's thesis* (supervisor: S. F. Vyboishchikov), Universitat de Girona, 2026.

E. Kocer, J. K. Mason, H. Erturk, *J. Chem. Phys.* **150**, 154102 (2019).
