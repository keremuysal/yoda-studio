# -*- mode: python ; coding: utf-8 -*-

import os
import sys
from PyInstaller.utils.hooks import collect_data_files, collect_submodules

block_cipher = None

datas = [
    ('yoda.png', '.'),
    ('yoda.ico', '.'),
]
datas += collect_data_files('pyvista')

hiddenimports = [
    'vtkmodules.all',
    'vtkmodules.qt.QVTKRenderWindowInteractor',
    'vtkmodules.util.numpy_support',
    'scipy.spatial.transform.rotation',
    'scipy.spatial.ckdtree',
    'scipy.optimize',
    'scipy.sparse.csgraph',
    'trimesh',
    'pyvista',
    'pyvistaqt',
    'PIL.Image',
    'requests',
    'PySide6.QtOpenGLWidgets',
    'PySide6.QtPrintSupport',
    'PySide6.QtSvg',
    'PySide6.QtSvgWidgets',
]
hiddenimports += collect_submodules('yoda_core')
hiddenimports += collect_submodules('yoda_ui')

a = Analysis(
    ['app.py'],
    pathex=['.'],
    binaries=[],
    datas=datas,
    hiddenimports=hiddenimports,
    hookspath=[],
    hooksconfig={},
    runtime_hooks=[],
    excludes=['tkinter', 'matplotlib'],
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
    upx=False,
    console=False,
    disable_windowed_traceback=False,
    argv_emulation=False,
    target_arch=None,
    codesign_identity=None,
    entitlements_file=None,
    icon='yoda.ico' if (sys.platform == 'win32' and os.path.exists('yoda.ico')) else None,
)

coll = COLLECT(
    exe,
    a.binaries,
    a.zipfiles,
    a.datas,
    strip=False,
    upx=False,
    upx_exclude=[],
    name='YodaStudio',
)

if sys.platform == 'darwin':
    app = BUNDLE(
        coll,
        name='YodaStudio.app',
        icon=None,
        bundle_identifier='com.keremuysal.yodastudio',
    )
