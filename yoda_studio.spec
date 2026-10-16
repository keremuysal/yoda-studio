# -*- mode: python ; coding: utf-8 -*-

import os
from PyInstaller.utils.hooks import collect_data_files, collect_submodules

block_cipher = None

datas = [
    ('yoda.png', '.'),
    ('yoda.ico', '.'),
]

try:
    datas += collect_data_files('pyvista')
except Exception:
    pass

try:
    datas += collect_data_files('matplotlib')
except Exception:
    pass

hiddenimports = [
    'vtkmodules.all',
    'vtkmodules.qt.QVTKRenderWindowInteractor',
    'vtkmodules.util.numpy_support',
    'scipy.spatial.transform.rotation',
    'scipy.spatial.ckdtree',
    'trimesh',
    'pyvista',
    'pyvistaqt',
    'matplotlib',
    'matplotlib.colors',
    'matplotlib.cm',
    'PIL',
    'requests',
]

try:
    hiddenimports += collect_submodules('yoda_core')
except Exception:
    pass

a = Analysis(
    ['app.py'],
    pathex=['.'],
    binaries=[],
    datas=datas,
    hiddenimports=hiddenimports,
    hookspath=[],
    hooksconfig={},
    runtime_hooks=[],
    excludes=['tkinter'],
    win_no_prefer_redirects=False,
    win_private_assemblies=False,
    cipher=block_cipher,
    noarchive=False,
)

pyz = PYZ(a.pure, a.zipped_data, cipher=block_cipher)

exe = EXE(
    pyz,
    a.scripts,
    [],
    exclude_binaries=True,
    name='YodaStudio',
    debug=False,
    bootloader_ignore_signals=False,
    strip=False,
    upx=True,
    console=False,
    disable_windowed_traceback=False,
    argv_emulation=False,
    target_arch=None,
    codesign_identity=None,
    entitlements_file=None,
    icon='yoda.ico' if os.path.exists('yoda.ico') else None,
)

coll = COLLECT(
    exe,
    a.binaries,
    a.zipfiles,
    a.datas,
    strip=False,
    upx=True,
    upx_exclude=[],
    name='YodaStudio',
)
