# -*- mode: python ; coding: utf-8 -*-
from PyInstaller.utils.hooks import collect_submodules, collect_data_files

hidden_imports = [
    "PySide6.QtWebEngineWidgets",
    "PySide6.QtWebEngineCore",
    "PySide6.QtWebChannel",
    "PySide6.QtPrintSupport",
    "matplotlib.backends.backend_qtagg",
    "Bio.Align",
    "Bio.Phylo",
    "Bio.Blast.NCBIWWW",
    "Bio.Blast.NCBIXML",
    "Bio.Data.CodonTable",
    "openpyxl",
    "pubchempy",
    "rdkit",
    "rdkit.Chem",
    "rdkit.Chem.Descriptors",
    "rdkit.Chem.Lipinski",
]
hidden_imports += collect_submodules("rdkit")

datas = []
datas += collect_data_files("Bio")

a = Analysis(
    ["ncbi_desktop.py"],
    pathex=[],
    binaries=[],
    datas=datas,
    hiddenimports=hidden_imports,
    hookspath=[],
    hooksconfig={},
    runtime_hooks=[],
    excludes=["tkinter"],
    noarchive=False,
)

pyz = PYZ(a.pure)

exe = EXE(
    pyz,
    a.scripts,
    [],
    exclude_binaries=True,
    name="BiyoinformatikAsistani",
    debug=False,
    bootloader_ignore_signals=False,
    strip=False,
    upx=False,
    console=False,
    disable_windowed_traceback=False,
)

coll = COLLECT(
    exe,
    a.binaries,
    a.datas,
    strip=False,
    upx=False,
    upx_exclude=[],
    name="BiyoinformatikAsistani",
)
