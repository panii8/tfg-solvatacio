# Finestra de l'aplicatiu: enganxar la geometria, triar el dissolvent i prémer Calcular.
# Els càlculs són els de tfg_predict.py; aquí només hi ha la finestra.

from pathlib import Path
import ctypes
import re
import sys
import tkinter as tk
from tkinter import ttk, filedialog, messagebox

import tfg_predict as app

Folder = Path(__file__).resolve().parent
Model = app.LoadModel()
Solvents = sorted(Model['Solvents'], key=str.lower)
# «solvent=nom» a les línies #; accepta parèntesis dins del nom, no el que tanca SCRF=(...)
SolventInText = r'(?i)(solvent\s*=\s*)((?:[^\s,()]|\([^\s,()]*\))+)'
TextSolvent = None  # el dissolvent que hi ha ara escrit al text


def ShowError(text):
    messagebox.showerror("Error", str(text).split(" La llista sencera")[0])


def FilterSolvents(event):
    written = SolventBox.get().lower()
    SolventBox['values'] = [s for s in Solvents if written in s.lower()]


def TextToList(event=None):
    # el text mana la llista: si canvia el dissolvent escrit, la llista el mostra
    global TextSolvent
    GeometryBox.edit_modified(False)  # així tkinter torna a avisar del pròxim canvi
    Names = {found[1].lower() for found in re.findall(SolventInText, GeometryBox.get('1.0', 'end'))}
    if len(Names) > 1:
        Name = "(diversos)"
    else:
        Name = next(iter(Names), None)
    if Name != TextSolvent:
        TextSolvent = Name
        if Name:
            SolventBox.set(next((s for s in Solvents if s.lower() == Name), Name))


def ListToText(event=None):
    # la llista mana el text: el dissolvent triat s'escriu a totes les línies #
    global TextSolvent
    solvent = SolventBox.get().strip()
    if TextSolvent is None or not solvent or solvent.lower() == TextSolvent:
        return
    text = GeometryBox.get('1.0', 'end-1c')
    GeometryBox.delete('1.0', 'end')
    GeometryBox.insert('1.0', re.sub(SolventInText, lambda found: found.group(1) + solvent, text))
    TextSolvent = solvent.lower()


def OpenFile():
    FileName = filedialog.askopenfilename(
        title="Obrir geometria",
        filetypes=[("Geometries", "*.gjf *.com *.xyz *.x *.txt"), ("Tots els fitxers", "*.*")])
    if not FileName:
        return
    try:
        text = Path(FileName).read_text(encoding='utf-8-sig')
    except (OSError, UnicodeDecodeError) as error:
        ShowError(f"No puc llegir el fitxer: {error}")
        return
    GeometryBox.delete('1.0', 'end')
    GeometryBox.insert('1.0', text)
    NameBox.delete(0, 'end')
    NameBox.insert(0, Path(FileName).stem)


def ReadWindow():
    TextToList()
    ListToText()  # per si s'ha escrit a la llista sense prémer-hi cap opció
    text = GeometryBox.get('1.0', 'end').strip()
    if not text:
        raise SystemExit("Enganxa la geometria o obre un fitxer")
    if any(line.lstrip().startswith('#') for line in text.splitlines()):
        return app.ReadText(text, "entrada")

    # si no, són només les coordenades d'una molècula, i el dissolvent és el de la llista
    solvent = SolventBox.get().strip()
    if not solvent:
        raise SystemExit("Tria un dissolvent")
    lines = text.splitlines()
    if len(lines[0].split()) == 1 and lines[0].strip().isdigit():
        lines = lines[2:]
    Charge = "0 1"
    if lines and len(lines[0].split()) == 2 and all(p.lstrip('-').isdigit() for p in lines[0].split()):
        Charge = lines.pop(0)
    Name = NameBox.get().strip() or "molècula"
    Job = f"# solvent={solvent}\n\n{Name}\n\n{Charge}\n" + "\n".join(lines).strip()
    return app.ReadText(Job, "entrada")


def Calculate():
    ResultBox.delete('1.0', 'end')
    try:
        Molecules = ReadWindow()
        app.CheckMolecules(Molecules, Model, "entrada")
        window.config(cursor='watch')
        window.update_idletasks()
        Text = app.Report(Molecules, Model, ShowAtoms.get())
    except SystemExit as error:  # els errors de tfg_predict.py arriben així
        ShowError(error)
        return
    finally:
        window.config(cursor='')
    ResultBox.insert('1.0', Text)


def SaveResults():
    Text = ResultBox.get('1.0', 'end').strip()
    if not Text:
        ShowError("Encara no hi ha cap resultat")
        return
    FileName = filedialog.asksaveasfilename(
        title="Desar els resultats", defaultextension=".out",
        filetypes=[("Resultats", "*.out"), ("Text", "*.txt")])
    if FileName:
        Path(FileName).write_text(Text + '\n', encoding='utf-8')


def TextArea(parent, height):
    frame = ttk.Frame(parent)
    box = tk.Text(frame, height=height, width=126, wrap='none', font=('Consolas', 10), undo=True)
    vertical = ttk.Scrollbar(frame, orient='vertical', command=box.yview)
    horizontal = ttk.Scrollbar(frame, orient='horizontal', command=box.xview)
    box.config(yscrollcommand=vertical.set, xscrollcommand=horizontal.set)
    box.grid(row=0, column=0, sticky='nsew')
    vertical.grid(row=0, column=1, sticky='ns')
    horizontal.grid(row=1, column=0, sticky='ew')
    frame.rowconfigure(0, weight=1)
    frame.columnconfigure(0, weight=1)
    return frame, box


# ---- La finestra ----

if sys.platform == 'win32':
    ctypes.windll.shell32.SetCurrentProcessExplicitAppUserModelID('udg.tfg.solvatacio')
window = tk.Tk()
window.title("Energia de solvatació")
main = ttk.Frame(window, padding=10)
main.pack(fill='both', expand=True)
# les imatges s'han de guardar en una variable: si no, tkinter les esborra
Icon = tk.PhotoImage(file=Folder / "udg_logo.png")
window.iconphoto(True, Icon)
Logo = tk.PhotoImage(file=Folder / "udg_logo_72.png")

header = ttk.Frame(main)
header.pack(anchor='w', pady=(0, 10))
ttk.Label(header, image=Logo).pack(side='left')
titles = ttk.Frame(header)
titles.pack(side='left', padx=12)
ttk.Label(titles, text="Energia de solvatació", font=('Segoe UI', 16, 'bold')).pack(anchor='w')

ttk.Label(main, text="Geometria: enganxa les línies «símbol x y z», o obre un fitxer").pack(anchor='w')
GeometryFrame, GeometryBox = TextArea(main, 8)
GeometryFrame.pack(fill='both', expand=True, pady=4)
ttk.Button(main, text="Obrir fitxer...", command=OpenFile).pack(anchor='w')
ttk.Label(main, text="Entrada sencera (amb línies #): el nom surt del text. El dissolvent es pot "
                     "canviar al text o a la llista, que els canvia tots").pack(anchor='w')

ttk.Label(main, text="2. Opcions").pack(anchor='w', pady=(10, 0))
options = ttk.Frame(main)
options.pack(anchor='w', pady=4)
ttk.Label(options, text="Dissolvent:").pack(side='left')
SolventBox = ttk.Combobox(options, values=Solvents, width=34)
SolventBox.set("water")
SolventBox.bind('<KeyRelease>', FilterSolvents)
SolventBox.bind('<<ComboboxSelected>>', ListToText)
GeometryBox.bind('<<Modified>>', TextToList)
SolventBox.pack(side='left', padx=(4, 15))
ttk.Label(options, text="Nom:").pack(side='left')
NameBox = ttk.Entry(options, width=24)
NameBox.pack(side='left', padx=(4, 15))
ShowAtoms = tk.BooleanVar(value=False)
ttk.Checkbutton(options, text="Contribucions per àtom", variable=ShowAtoms).pack(side='left')

ttk.Button(main, text="3. Calcular", command=Calculate).pack(anchor='w', pady=8)

ttk.Label(main, text="Resultats").pack(anchor='w')
ResultFrame, ResultBox = TextArea(main, 12)
ResultFrame.pack(fill='both', expand=True, pady=4)
ttk.Button(main, text="Desar resultats...", command=SaveResults).pack(anchor='w')

if __name__ == "__main__":
    window.mainloop()
