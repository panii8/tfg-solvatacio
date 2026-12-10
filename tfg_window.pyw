# Application window: paste the geometry, choose the solvent and press Calculate.
# All calculations live in tfg_predict.py; this file is only the window.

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
# 'solvent=name' on the # lines; allows parentheses inside the name, not the one closing SCRF=(...)
SolventInText = r'(?i)(solvent\s*=\s*)((?:[^\s,()]|\([^\s,()]*\))+)'
TextSolvent = None  # the solvent currently written in the text


def ShowError(text):
    messagebox.showerror("Error", str(text).split(" Full list")[0])


def FilterSolvents(event):
    written = SolventBox.get().lower()
    SolventBox['values'] = [s for s in Solvents if written in s.lower()]


def TextToList(event=None):
    # text drives the list: when the written solvent changes, the list shows it
    global TextSolvent
    GeometryBox.edit_modified(False)  # so tkinter reports the next change again
    Names = {found[1].lower() for found in re.findall(SolventInText, GeometryBox.get('1.0', 'end'))}
    if len(Names) > 1:
        Name = "(several)"
    else:
        Name = next(iter(Names), None)
    if Name != TextSolvent:
        TextSolvent = Name
        if Name:
            SolventBox.set(next((s for s in Solvents if s.lower() == Name), Name))


def ListToText(event=None):
    # list drives the text: the chosen solvent is written on every # line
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
        title="Open geometry",
        filetypes=[("Geometries", "*.gjf *.com *.xyz *.x *.txt"), ("All files", "*.*")])
    if not FileName:
        return
    try:
        text = Path(FileName).read_text(encoding='utf-8-sig')
    except (OSError, UnicodeDecodeError) as error:
        ShowError(f"Cannot read the file: {error}")
        return
    GeometryBox.delete('1.0', 'end')
    GeometryBox.insert('1.0', text)
    NameBox.delete(0, 'end')
    NameBox.insert(0, Path(FileName).stem)


def ReadWindow():
    TextToList()
    ListToText()  # in case something was typed in the list without picking an option
    text = GeometryBox.get('1.0', 'end').strip()
    if not text:
        raise SystemExit("Paste a geometry or open a file")
    if any(line.lstrip().startswith('#') for line in text.splitlines()):
        return app.ReadText(text, "input")

    # otherwise these are just the coordinates of one molecule, and the list gives the solvent
    solvent = SolventBox.get().strip()
    if not solvent:
        raise SystemExit("Choose a solvent")
    lines = text.splitlines()
    if len(lines[0].split()) == 1 and lines[0].strip().isdigit():
        lines = lines[2:]
    Charge = "0 1"
    if lines and len(lines[0].split()) == 2 and all(p.lstrip('-').isdigit() for p in lines[0].split()):
        Charge = lines.pop(0)
    Name = NameBox.get().strip() or "molecule"
    Job = f"# solvent={solvent}\n\n{Name}\n\n{Charge}\n" + "\n".join(lines).strip()
    return app.ReadText(Job, "input")


def Calculate():
    ResultBox.delete('1.0', 'end')
    try:
        Molecules = ReadWindow()
        app.CheckMolecules(Molecules, Model, "input")
        window.config(cursor='watch')
        window.update_idletasks()
        Text = app.Report(Molecules, Model, ShowAtoms.get())
    except SystemExit as error:  # errors from tfg_predict.py arrive this way
        ShowError(error)
        return
    finally:
        window.config(cursor='')
    ResultBox.insert('1.0', Text)


def SaveResults():
    Text = ResultBox.get('1.0', 'end').strip()
    if not Text:
        ShowError("There is no result yet")
        return
    FileName = filedialog.asksaveasfilename(
        title="Save results", defaultextension=".out",
        filetypes=[("Results", "*.out"), ("Text", "*.txt")])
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


# ---- The window ----

if sys.platform == 'win32':
    ctypes.windll.shell32.SetCurrentProcessExplicitAppUserModelID('udg.tfg.solvation')
window = tk.Tk()
window.title("Solvation energy")
main = ttk.Frame(window, padding=10)
main.pack(fill='both', expand=True)
# images must be kept in a variable, or tkinter deletes them
Icon = tk.PhotoImage(file=Folder / "udg_logo.png")
window.iconphoto(True, Icon)
Logo = tk.PhotoImage(file=Folder / "udg_logo_72.png")

header = ttk.Frame(main)
header.pack(anchor='w', pady=(0, 10))
ttk.Label(header, image=Logo).pack(side='left')
titles = ttk.Frame(header)
titles.pack(side='left', padx=12)
ttk.Label(titles, text="Solvation energy", font=('Segoe UI', 16, 'bold')).pack(anchor='w')

ttk.Label(main, text="Geometry: paste the 'symbol x y z' lines, or open a file").pack(anchor='w')
GeometryFrame, GeometryBox = TextArea(main, 8)
GeometryFrame.pack(fill='both', expand=True, pady=4)
ttk.Button(main, text="Open file...", command=OpenFile).pack(anchor='w')
ttk.Label(main, text="Full input (with # lines): the name comes from the text. The solvent can be "
                     "changed in the text or in the list, which changes all of them").pack(anchor='w')

ttk.Label(main, text="2. Options").pack(anchor='w', pady=(10, 0))
options = ttk.Frame(main)
options.pack(anchor='w', pady=4)
ttk.Label(options, text="Solvent:").pack(side='left')
SolventBox = ttk.Combobox(options, values=Solvents, width=34)
SolventBox.set("water")
SolventBox.bind('<KeyRelease>', FilterSolvents)
SolventBox.bind('<<ComboboxSelected>>', ListToText)
GeometryBox.bind('<<Modified>>', TextToList)
SolventBox.pack(side='left', padx=(4, 15))
ttk.Label(options, text="Name:").pack(side='left')
NameBox = ttk.Entry(options, width=24)
NameBox.pack(side='left', padx=(4, 15))
ShowAtoms = tk.BooleanVar(value=False)
ttk.Checkbutton(options, text="Contributions per atom", variable=ShowAtoms).pack(side='left')

ttk.Button(main, text="3. Calculate", command=Calculate).pack(anchor='w', pady=8)

ttk.Label(main, text="Results").pack(anchor='w')
ResultFrame, ResultBox = TextArea(main, 12)
ResultFrame.pack(fill='both', expand=True, pady=4)
ttk.Button(main, text="Save results...", command=SaveResults).pack(anchor='w')

if __name__ == "__main__":
    window.mainloop()
