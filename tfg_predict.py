# Prediu l'energia lliure de solvatació amb el model final ja entrenat. No entrena res.
# Ús: python tfg_predict.py entrada.gjf [altres fitxers] [--atoms]
#     --atoms     escriu també la contribució de cada àtom
#     --solvents  llista els dissolvents que el model coneix
# Per cada fitxer d'entrada escriu els resultats en pantalla i en un fitxer .out al seu costat.
#
# Entrada a l'estil de Gaussian, coordenades en ångströms. Diverses molècules se separen amb --Link1--
#     # solvent=water              (també val # SCRF=(SMD,Solvent=Water))
#
#     nom de la molècula
#
#     0 1                          (càrrega i multiplicitat)
#     C   0.000   0.000   0.000    (símbol o número atòmic, x, y, z)
#     ...
#                                  (línia en blanc al final de la geometria)

from difflib import get_close_matches
from pathlib import Path
import pickle
import re
import sys

import ase.data
import numpy as np
import torch
from scipy.special import sph_harm_y

ModelFile = Path(__file__).resolve().parent / "model_final.pkl"
Units = {'kcal/mol': 1.0, 'kJ/mol': 4.184, 'eV': 1 / 23.060548, 'hartree': 1 / 627.509474}
Decimals = {'kcal/mol': 3, 'kJ/mol': 3, 'eV': 5, 'hartree': 6}
CHARGE = r'\s*-?\d+\s+\d+\s*'


# ---- Lectura de l'entrada ----

def ReadAtom(line, where):
    parts = line.split()
    try:
        if len(parts) != 4:
            raise ValueError
        symbol = ase.data.chemical_symbols[int(parts[0])] if parts[0].isdigit() else parts[0].capitalize()
        number = ase.data.atomic_numbers[symbol]
        xyz = [float(p) for p in parts[1:]]
        if number == 0 or not np.all(np.isfinite(xyz)):
            raise ValueError
    except (ValueError, KeyError, IndexError):
        raise SystemExit(f"{where}: no és una línia d'àtom (símbol x y z): {line.strip()!r}")
    return symbol, number, xyz


def IsAtom(line):
    try:
        ReadAtom(line, '')
    except SystemExit:
        return False
    return True


def ReadJob(text, where):
    lines = text.strip().splitlines()
    route = [i for i, line in enumerate(lines) if line.lstrip().startswith('#')]
    if not route:
        raise SystemExit(f"{where}: falta la línia que comença amb #, amb solvent=nom")
    Route = []
    for line in lines[route[0]:]:
        if not line.strip() or re.fullmatch(CHARGE, line):
            break
        Route.append(line)
    found = re.search(r'solvent\s*=\s*([^\s,]+)', ' '.join(Route), re.IGNORECASE)
    if not found:
        raise SystemExit(f"{where}: la línia # no diu el dissolvent (solvent=nom)")
    solvent = found.group(1)
    while solvent.endswith(')') and solvent.count(')') > solvent.count('('):
        solvent = solvent[:-1]

    AfterRoute = route[0] + len(Route)
    for start in range(AfterRoute, len(lines)):
        if re.fullmatch(CHARGE, lines[start]):
            break
    else:
        raise SystemExit(f"{where}: falta la línia de càrrega i multiplicitat, per exemple: 0 1")
    if int(lines[start].split()[0]) != 0:
        raise SystemExit(f"{where}: el model només s'ha entrenat amb molècules neutres (càrrega 0)")
    title = ' '.join(line.strip() for line in lines[AfterRoute:start] if line.strip())

    symbols, numbers, coords = [], [], []
    end = len(lines)
    for i in range(start + 1, len(lines)):
        if not lines[i].strip():
            end = i
            break
        symbol, number, xyz = ReadAtom(lines[i], where)
        symbols.append(symbol)
        numbers.append(number)
        coords.append(xyz)
    if any(IsAtom(line) for line in lines[end:]):
        raise SystemExit(f"{where}: hi ha àtoms després d'una línia en blanc; la geometria ha d'anar seguida")
    if not symbols:
        raise SystemExit(f"{where}: no hi ha cap àtom")
    return {'name': title or where, 'solvent': solvent, 'symbols': symbols,
            'atomic_numbers': numbers, 'XYZ': np.array(coords), 'Natoms': len(symbols),
            'multiplicity': int(lines[start].split()[1])}


def ReadText(text, Name):
    blocks = [b for b in re.split(r'(?im)^\s*--link1--\s*$', text) if b.strip()]
    if not blocks:
        raise SystemExit(f"{Name}: no hi ha res")
    return [ReadJob(block, f"{Name}, molècula {k}") for k, block in enumerate(blocks, 1)]


def ReadInput(FileName):
    return ReadText(Path(FileName).read_text(encoding='utf-8-sig'), Path(FileName).name)


# ---- Descriptor: les mateixes funcions de tfg_main.py ----

def Distances(molecule):
    XYZ = molecule['XYZ']
    vectors = XYZ[:, None, :] - XYZ[None, :, :]
    return np.linalg.norm(vectors, axis=2)


def g(nmax, r, rc):
    # base radial ortogonal de Kocer et al. (2019)
    n_values = np.arange(nmax + 1)
    e = n_values**2 * (n_values + 2)**2 / (4 * (n_values + 1)**4 + 1)
    d = np.ones(nmax + 1)
    for n in range(1, nmax + 1):
        d[n] = 1 - e[n] / d[n - 1]
    f_table = np.zeros((nmax + 1, len(r)))
    g_table = np.zeros((nmax + 1, len(r)))
    for k in range(nmax + 1):
        a = (k + 1) * np.pi * r / rc
        b = (k + 2) * np.pi * r / rc
        front = (-1)**k * np.sqrt(2) * np.pi / rc**1.5
        front = front * (k + 1) * (k + 2) / np.sqrt((k + 1)**2 + (k + 2)**2)
        f_table[k] = front * (np.sin(a) / a + np.sin(b) / b)
        if k == 0:
            g_table[k] = f_table[k]
        else:
            g_table[k] = (f_table[k] + np.sqrt(e[k] / d[k - 1]) * g_table[k - 1]) / np.sqrt(d[k])
    return g_table


def Neighbours(molecule, i, rc):
    vectors = molecule['XYZ'] - molecule['XYZ'][i]
    rij = molecule['Distances'][i]
    neighbours = rij < rc
    neighbours[i] = False
    vectors = vectors[neighbours]
    rij = rij[neighbours]
    theta = np.arccos(vectors[:, 2] / rij)
    phi = np.arctan2(vectors[:, 1], vectors[:, 0])
    return neighbours, rij, theta, phi


def DescriptorP(molecule, i, rc, nmax, lmax):
    neighbours, rij, theta, phi = Neighbours(molecule, i, rc)
    G = g(nmax, rij, rc)
    c = np.zeros((nmax + 1, lmax + 1, 2 * lmax + 1), dtype=complex)
    for l in range(lmax + 1):
        for m in range(-l, l + 1):
            Y = sph_harm_y(l, m, theta, phi)
            c[:, l, m + lmax] = G @ np.conj(Y)
    # p_nl = suma sobre m de |c_nlm|^2, invariant per rotació
    return np.sum(np.abs(c)**2, axis=2).ravel()


def GroupMembership(symbols, SpeciesGroups):
    Membership = np.array([[s in elements for elements in SpeciesGroups] for s in symbols], dtype=float)
    Membership[:, -1] = 1 - Membership[:, :-1].sum(axis=1)
    return Membership


def DescriptorSpecies(molecule, i, rc, nmax, lmax):
    # el mateix p_nl, però sumant per separat els veïns de cada grup d'elements
    neighbours, rij, theta, phi = Neighbours(molecule, i, rc)
    Membership = molecule['Membership'][neighbours]
    G = g(nmax, rij, rc)
    c = np.zeros((Membership.shape[1], nmax + 1, lmax + 1, 2 * lmax + 1), dtype=complex)
    for l in range(lmax + 1):
        for m in range(-l, l + 1):
            Y = sph_harm_y(l, m, theta, phi)
            c[:, :, l, m + lmax] = ((G * np.conj(Y)) @ Membership).T
    return np.sum(np.abs(c)**2, axis=3).ravel()


def AtomFeatures(molecule, Model):
    # una fila per àtom, amb les columnes en el mateix ordre que a l'entrenament:
    # Z, element (one-hot), Kocer, Kocer per element del veí, dissolvent i is_water
    S = Model['Settings']
    N = molecule['Natoms']
    molecule['Distances'] = Distances(molecule)
    molecule['Membership'] = GroupMembership(molecule['symbols'], Model['SpeciesGroups'])
    Elements = Model['Elements']
    Z = np.array(molecule['atomic_numbers'], dtype=float)[:, None]
    OneHot = np.zeros((N, len(Elements) + 1))
    for i, s in enumerate(molecule['symbols']):
        OneHot[i, Elements.index(s) if s in Elements else len(Elements)] = 1
    Kocer = np.array([DescriptorP(molecule, i, S['rc'], S['nmax'], S['lmax']) for i in range(N)])
    Species = np.array([DescriptorSpecies(molecule, i, S['rc'], S['SpeciesNmax'], S['SpeciesLmax'])
                        for i in range(N)])
    Solvent = np.tile(Model['Solvents'][molecule['solvent']], (N, 1))
    X = np.concatenate([Z, OneHot, Kocer, Species, Solvent], axis=1).astype(np.float32)
    assert X.shape[1] == len(Model['ColumnNames'])
    return X


# ---- La xarxa ----

activation_functions = {
    'relu': torch.nn.ReLU(),
    'sigmoid': torch.nn.Sigmoid(),
    'tanh': torch.nn.Tanh(),
}


class AtomwiseNetwork(torch.nn.Module):
    def __init__(self, input_dim, nodes, activation):
        super().__init__()
        sizes = [input_dim] + list(nodes)
        self.layers = torch.nn.ModuleList(
            [torch.nn.Linear(sizes[i], sizes[i + 1]) for i in range(len(nodes))])
        self.out = torch.nn.Linear(sizes[-1], 1)
        self.activation = activation_functions[activation]

    def forward(self, x):
        for layer in self.layers:
            x = self.activation(layer(x))
        return self.out(x).squeeze(-1)  # un valor per àtom; la suma és ΔG solv


def LoadModel():
    # pickle executa el que hi ha al fitxer: només s'ha d'obrir un model_final.pkl propi
    with open(ModelFile, "rb") as f:
        Model = pickle.load(f)
    Model['Networks'] = []
    for state in Model['States']:
        Network = AtomwiseNetwork(len(Model['ColumnNames']), Model['NumberOfNodes'], Model['Activation'])
        Network.load_state_dict({name: torch.from_numpy(value) for name, value in state.items()})
        Network.eval()
        Model['Networks'].append(Network)
    return Model


def FindSolvent(name, Model, where):
    Known = {s.lower(): s for s in Model['Solvents']}
    if name.lower() in Known:
        return Known[name.lower()]
    Similar = [Known[s] for s in get_close_matches(name.lower(), list(Known), n=5)]
    raise SystemExit(f"{where}: dissolvent desconegut: {name!r}. "
                     + (f"S'hi assemblen: {', '.join(Similar)}. " if Similar else "")
                     + "La llista sencera: python tfg_predict.py --solvents")


def Predict(molecule, Model):
    X = (AtomFeatures(molecule, Model) - Model['Mean']) / Model['Std']
    with torch.no_grad():
        Atoms = [Network(torch.from_numpy(X)).numpy() for Network in Model['Networks']]
    return np.mean(Atoms, axis=0)


def CheckMolecules(Molecules, Model, Name):
    for k, molecule in enumerate(Molecules, 1):
        where = f"{Name}, molècula {k}"
        molecule['solvent'] = FindSolvent(molecule['solvent'], Model, where)
        Closest = Distances(molecule) + 10 * np.eye(molecule['Natoms'])
        if Closest.min() < 0.4:
            raise SystemExit(f"{where}: hi ha dos àtoms a menys de 0.4 Å; revisa les coordenades")


# ---- Sortida ----

def Values(kcal):
    return ''.join(f"{kcal * factor:14.{Decimals[unit]}f}" for unit, factor in Units.items())


def Report(Molecules, Model, ShowAtoms):
    Header = ''.join(f"{unit:>14s}" for unit in Units)
    Lines = ["ΔG de solvatació predita", f"{'#':>4s}  {'molècula':30s} {'dissolvent':24s} {'àtoms':>5s}{Header}"]
    Details, Warnings = [], []
    for k, molecule in enumerate(Molecules, 1):
        Atoms = Predict(molecule, Model)
        Lines.append(f"{k:4d}  {molecule['name'][:30]:30s} {molecule['solvent'][:24]:24s} "
                     f"{molecule['Natoms']:5d}{Values(Atoms.sum())}")
        New = sorted({s for s, z in zip(molecule['symbols'], molecule['atomic_numbers'])
                      if z not in Model['TrainAtomicNumbers']})
        if New:
            Warnings.append(f"AVÍS, molècula {k}: elements que no eren a l'entrenament ({', '.join(New)}); "
                            "el resultat no és fiable")
        if molecule['multiplicity'] != 1 or sum(molecule['atomic_numbers']) % 2 == 1:
            Warnings.append(f"AVÍS, molècula {k}: radical o multiplicitat diferent d'1; el model no té en "
                            "compte l'espín i el resultat no és fiable")
        if ShowAtoms:
            Details += ['', f"Contribucions per àtom, molècula {k}: {molecule['name']}",
                        f"{'àtom':>6s}  {'':3s}{Header}"]
            Details += [f"{i:6d}  {s:3s}{Values(value)}"
                        for i, (s, value) in enumerate(zip(molecule['symbols'], Atoms), 1)]
            Details.append(f"{'suma':>6s}  {'':3s}{Values(Atoms.sum())}")
    return '\n'.join(Lines + Warnings + Details)


def Main(Arguments):
    Options = [a for a in Arguments if a.startswith('--')]
    FileNames = [a for a in Arguments if not a.startswith('--')]
    Unknown = [a for a in Options if a not in ('--atoms', '--solvents')]
    if Unknown:
        raise SystemExit(f"Opció desconeguda: {', '.join(Unknown)}. Les que hi ha: --atoms, --solvents")
    Model = LoadModel()
    if '--solvents' in Options:
        print('\n'.join(sorted(Model['Solvents'])))
        return
    if not FileNames:
        FileNames = [input("Fitxer d'entrada: ").strip()]
    for FileName in FileNames:
        if not Path(FileName).is_file():
            raise SystemExit(f"No trobo el fitxer: {FileName}")
        if Path(FileName).suffix.lower() == '.out':
            raise SystemExit(f"{FileName}: l'entrada no pot acabar en .out, perquè la sortida la trepitjaria")

    # primer es llegeixen i es comproven totes les entrades: un error surt abans de calcular res
    Jobs = {FileName: ReadInput(FileName) for FileName in FileNames}
    for FileName, Molecules in Jobs.items():
        CheckMolecules(Molecules, Model, Path(FileName).name)

    for FileName, Molecules in Jobs.items():
        Text = Report(Molecules, Model, '--atoms' in Options)
        print(Text)
        Path(FileName).with_suffix('.out').write_text(Text + '\n', encoding='utf-8')


if __name__ == "__main__":
    if hasattr(sys.stdout, 'reconfigure'):
        sys.stdout.reconfigure(encoding='utf-8')
    Main(sys.argv[1:])
