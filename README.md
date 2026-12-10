# Energia de solvatació

Aplicatiu que prediu l'energia lliure de solvatació (ΔG) d'una molècula neutra en
un dissolvent, amb una xarxa neuronal atomista ja entrenada. No entrena res.

Treball de Fi de Grau d'Enric Paniagua, Universitat de Girona.
Tutor: Sergei Vyboishchikov.

## Com funciona

Cada àtom es descriu amb nombres que no canvien en girar o desplaçar la molècula
(el descriptor de Kocer, Mason i Erturk) i amb les dades del dissolvent. La xarxa
dona una contribució per àtom, i la suma és la ΔG de solvatació.

| | |
|---|---|
| Dades | Bases d'Acree, Truhlar i Mobley (6.350 files) |
| Dissolvents | 116 |
| Columnes per àtom | 160 |
| Xarxa | Dues capes ocultes (64 i 32 nodes), ReLU |
| RMSE de test | 0,437 kcal/mol (en aigua, 1,017) |

## Instal·lació

Cal Python 3.10 o més nou. En Windows, en instal·lar-lo marca
«Add python.exe to PATH».

```
git clone https://github.com/panii8/tfg-solvatacio.git
cd tfg-solvatacio
python -m pip install -r requirements.txt
```

També es pot baixar amb el botó «Code», «Download ZIP».

Comprovació:

```
python tfg_predict.py exemple.gjf
```

Ha de donar -11,840 i -6,746 kcal/mol, com a `exemple.out`. Vol dir que la
instal·lació és correcta, no que aquests siguin els valors experimentals.

En Linux o Mac, escriu `python3` en lloc de `python`.

## Finestra

Doble clic a `tfg_finestra.pyw`, o `python tfg_finestra.pyw`.

1. Enganxa la geometria o obre un fitxer.
2. Tria el dissolvent. Amb una entrada sencera (amb línies `#`), la llista mostra
   el dissolvent del text. Si en tries un altre, s'escriu a totes les línies `#`.
3. Prem «Calcular».

## Línia d'ordres

```
python tfg_predict.py entrada.gjf --atoms
python tfg_predict.py --solvents
```

La sortida surt en pantalla i en un fitxer `.out` al costat de l'entrada.
`--atoms` afegeix la contribució de cada àtom.

## Format d'entrada

A l'estil de Gaussian, coordenades en Å:

```
# solvent=water

nom de la molècula

0 1
C   0.000   0.000   0.000
...

--Link1--
```

`--Link1--` separa una molècula de la següent. També val
`# SCRF=(SMD,Solvent=Water)`.

## Límits

- Només molècules neutres.
- El model no té en compte l'espín: amb radicals avisa que el resultat no és fiable.
- Amb elements que no eren a l'entrenament també avisa.
- L'aigua és on l'error és més gran.

## Fitxers

| Fitxer | Què és |
|---|---|
| `tfg_predict.py` | El programa, per línia d'ordres |
| `tfg_finestra.pyw` | La finestra |
| `model_final.pkl` | El model entrenat: xarxa, escalat i dissolvents |
| `exemple.gjf`, `exemple.out` | Entrada d'exemple i la sortida esperada |
| `udg_logo.png`, `udg_logo_72.png` | Els logos de la finestra |

`model_final.pkl` és un pickle, que pot executar codi en obrir-se. Fes servir
només el d'aquest repositori.

## Referència

E. Kocer, J. K. Mason, H. Erturk, *J. Chem. Phys.* **150**, 154102 (2019).
