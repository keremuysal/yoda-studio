# Yoda Studio — Teknik İnceleme ve Geliştirme Yol Haritası (ROADMAP)

Bu belge, `d:\Projeler\Yoda Studio` kod tabanının (5.419 satırlık `app.py`, 14 `yoda_core` alt modülü, 17 test dosyası, `yoda_studio.spec` ve `requirements.txt`) salt-okunur teknik denetimine dayanır. Tüm tespitler ve öneriler doğrudan kaynak dosya, sınıf, fonksiyon ve satır numaralarına referans verir.

---

## 1. Mimari, Kod Kalitesi ve Görsel Harita

### 1.1 Mevcut Yapısal Darboğazlar ve Kod Kokuları

1. **Monolitik `app.py` (5.419 satır, 13 sınıf) ve `ViewerWindow` God Class (~2.400 satır, ~75 metot)**:
   - Tek dosyada 531 satırlık satır içi i18n sözlüğü (`TRANSLATIONS` `app.py:109-639`), tema CSS'i (`DARK_THEME_CSS` `app.py:641-701`), 2 `QThread` işçisi (`FetchWorker` `app.py:706-727`, `BlastWorker` `app.py:730-810`), 6 pencere (`HomeWindow` `app.py:816-925`, `BaseAppWindow` `app.py:930-970`, `MSAWindow` `app.py:976-1071`, `BlastWindow` `app.py:1080-1185`, `AlignmentWindow` `app.py:1192-1324`, `StructuralAlignmentWindow` `app.py:1327-1626`), 5 bileşen/diyalog (`ResidueCellWidget` `app.py:1631-1778`, `SequenceInspectorWidget` `app.py:1779-2117`, `LigandDiagramDialog` `app.py:2189-2335`, `SmilesInputDialog` `app.py:2340-2455`, `MorphDialog` `app.py:2460-2795`, `TrajectoryPlayerBar` `app.py:2801-2988`) ve `ViewerWindow` (`app.py:2992-5391`) bir aradadır.
2. **God Module `yoda_core/structure.py` (1.281 satır)**:
   - PDB ayrıştırma (`PDBParser` `structure.py:100-346`), mmCIF ayrıştırma (`_read_cif_category` `structure.py:448`, `parse_mmcif_text` `structure.py:537-688`), ikincil yapı atama (`assign_ss_from_ranges` `structure.py:352`, `assign_ss_from_ca`), PDB yazıcı (`format_pdb` `structure.py:694`), geometri/Ramachandran/bağlanma cebi (`compute_ramachandran` `structure.py:894`, `find_binding_site_residues` `structure.py:958`) ve kovalent olmayan etkileşimler (`detect_disulfide_bridges` `structure.py:1041`, `detect_salt_bridges`, `detect_hydrogen_bonds`, `analyze_structure` `structure.py:1207`) tek dosyada toplanmıştır.
   - `analyze_structure()` içinde çalışma zamanı lazy import (`from .sasa import compute_sasa` `structure.py:1209`) gizli döngüsel bağımlılık riski taşır.
3. **Çekirdek Pakete `pyvista`/VTK Sızıntısı ve Eager `__init__.py`**:
   - `yoda_core/docking_io.py` doğrudan `pyvista` (`docking_io.py:13`) ve `.meshing` (`docking_io.py:17`) import eder (`build_pose_stick_mesh` `docking_io.py:531`).
   - `yoda_core/__init__.py` (`L2-54`) 12 alt modülü (dahil `docking_io`) eager olarak yükler; dolayısıyla en basit `import yoda_core` çağrısı bile headless/CLI veya birim test ortamında VTK/PyVista yükler. Ayrıca `pdb_io.py` `__init__.py` dışarısında unutulmuştur.
4. **Tipsiz `list[dict]` Veri Modeli ve Şema Kayması**:
   - Merkezi `Structure`/`Atom` konteyneri yoktur. Üreticiler uyumsuz anahtarlar üretir: `structure.py` `occupancy`, `partial_charge`, `formal_charge` alanlarını dışlar; `docking_io.py:_parse_pdbqt_atom_line` (`L251`) `occupancy`, `partial_charge`, `autodock_type` ekler; `smiles_builder.py:build_ligand_from_smiles` (`L866`) formal yükü ve açık bağ derecelerini atıp `bfactor=20.0` sabitler.
5. **Kod ve Sabit Duplikasyonları**:
   - Fibonacci küresi ve Shrake-Rupley oklüzyonu: `sasa.py:_cached_fibonacci_sphere` (`L68-80`) + `compute_atomic_sasa` (`L142-228`) vs `interaction_2d.py:compute_ligand_solvent_exposure` (`L551`).
   - Omurga (`CA`/`C4'`) zincir çıkarımı: `meshing.py:_backbone_segments` (`L181-211`) vs `structure_align.py:_backbone_chains` (`L109-136`).
   - Kovalent bağ tespiti: `structure.py:PDBParser.find_bonds` (`L302`) vs `interaction_2d.py:_perceive_ligand_bonds` (`L179`).
   - H-bağı ve cep tespiti: `structure.py:detect_hydrogen_bonds` / `find_binding_site_residues` (`L958`) vs `docking_io.py:analyze_pose_contacts` (`L605`) vs `interaction_2d.py:analyze_ligand_interactions` (`L793-1047`).
   - Sabit/yardımcı duplikasyonları: `smiles_builder.py:VDW_RADII` (`L71`) vs `constants.py:ELEMENTS` (`L6-29`); `_safe_float` (`structure.py` vs `docking_io.py:195`); koordinat dizisi çıkarma kalıbı 7 modülde tekrarlanır.
   - `constants.py` RGB görselleştirme paletlerini (`ELEMENTS`, `CHAIN_COLORS`, `PLDDT_BINS`) kimyasal yarıçaplar ve `BLOSUM62` (`L87-120`) ile karıştırır. `smiles_builder.py` Türkçe şablon/hata metinleri (`L26-34`, `L199-256`) sabitlerken `selection.py` i18n hata kodu (`L30-36`), `pdb_io.py` İngilizce kullanır.
6. **Kullanılmayan Importlar ve Ölü Semboller**:
   - `app.py` (`L48-102`): 19 kullanılmayan import — `MAX_SASA` (`L48`), `classify_residue_physicochemical` (`L55`), `compute_dihedral` (`L58`), `detect_hydrogen_bonds` (`L60`), `detect_salt_bridges` (`L61`), `detect_disulfide_bridges` (`L62`), `compute_atomic_sasa` (`L64`), `compute_residue_sasa` (`L65`), `project_ligand_2d` (`L66`), `PDBQTParser` (`L71`), `parse_pdbqt` (`L72`), `parse_pdbqt_file` (`L74`), `affinity_to_rgb` (`L75`), `FetchError` (`L87`), `compute_frame_rmsd` (`L95`), `compute_pairwise_rmsd` (`L96`), `compute_radius_of_gyration` (`L97`), `compute_rmsf` (`L98`), `match_structure_atoms` (`L101`), `relax_frame_geometry` (`L102`).
   - `yoda_core`: `electrostatics.py:14` (`cKDTree`), `morphing.py:15,20` (`field`, `AA3TO1`, `COVALENT_RADII`), `trajectory.py:11,17` (`re`, `PDBParser`), `smiles_builder.py:21` (`ELEMENTS`), `selection.py:403-404` (ölü `residue_one_letter` ve dosya ortası `import fnmatch` `L39`).

### 1.2 Dosya/Modül Bazlı Somut Refaktör Planı

| Mevcut Kaynak (Sınıf / Fonksiyon / Satır) | Hedef Modül | Amaç |
|---|---|---|
| `structure.py` (`list[dict]` şeması, `ParseReport`) | `yoda_core/model/structure.py` | NumPy Structure-of-Arrays (SoA) `Structure` sınıfı (`coords: float32[N,3]`, tipli diziler, `bonds`, `bond_orders`, `metadata`). |
| `structure.py` (`PDBParser` L100–346, `format_pdb` L694) | `yoda_core/io/pdb.py` | Salt PDB okuma/yazma. |
| `structure.py` (`_read_cif_category` L448, `parse_mmcif_text` L537–688) | `yoda_core/io/mmcif.py` | Tek geçişli mmCIF okuma + yeni mmCIF yazıcı. |
| `pdb_io.py`, `docking_io.py` (salt parser kısmı L1–490) | `yoda_core/io/fetch.py`, `yoda_core/io/pdbqt.py` | VTK bağımsız ağ/dosya I/O katmanı. |
| `meshing.py:_backbone_segments`, `structure_align.py:_backbone_chains`, `sasa.py:_cached_fibonacci_sphere` | `yoda_core/geometry/primitives.py` | Paylaşılan `extract_coords`, `extract_vdw_radii`, `extract_backbone_chains`, `fibonacci_sphere`, `shrake_rupley_occlusion`. |
| `structure.py` (`assign_ss_from_ranges` L352, `compute_ramachandran` L894, `compute_distance/angle/dihedral`) | `yoda_core/analysis/ss.py`, `yoda_core/analysis/geometry.py` | İkincil yapı (DSSP) ve geometri metrikleri. |
| `structure.py` (`detect_disulfide_bridges` L1041..`analyze_structure` L1207), `docking_io.py:analyze_pose_contacts` (L605), `interaction_2d.py:analyze_ligand_interactions` (L793–1047) | `yoda_core/analysis/interactions.py` | 3D görüntüleyici, rapor ve 2D diyagram için tek kovalent-olmayan etkileşim motoru. |
| `meshing.py`, `docking_io.py:build_pose_stick_mesh` (L531), `affinity_to_rgb` (L492), `interaction_2d.py` (SVG/2D projeksiyon) | `yoda_core/viz/meshing.py`, `yoda_core/viz/docking_mesh.py`, `yoda_core/viz/interaction_2d.py` | Tüm `pyvista`/`trimesh`/SVG görselleştirme kodunu opsiyonel `[gui]` katmanında toplama. |
| `yoda_core/__init__.py` (L2–54) | `yoda_core/__init__.py` | PEP 562 `__getattr__` ile lazy export; `pdb_io` dahil etme; VTK sızıntısını sıfırlama. |
| `app.py` (`TRANSLATIONS` L109–639, `DARK_THEME_CSS` L641–701) | `yoda_ui/i18n.py`, `yoda_ui/theme.py` | Dil sözlüğü (JSON/modül) ve Qt stil sayfası ayrımı. |
| `app.py` (`FetchWorker` L706–727, `BlastWorker` L730–810) | `yoda_ui/workers.py` | Ağ işçileri + yeni `QThreadPool`/`QRunnable` hesaplama işçileri. |
| `app.py` (`HomeWindow`..`StructuralAlignmentWindow` L816–1626) | `yoda_ui/windows/*.py` | Her pencere kendi modülünde. |
| `app.py` (`ResidueCellWidget`..`TrajectoryPlayerBar` L1631–2988) | `yoda_ui/widgets/`, `yoda_ui/dialogs/` | Yeniden kullanılabilir arayüz bileşenleri ve diyaloglar. |
| `app.py` (`ViewerWindow` L2992–5391) | `yoda_ui/viewer/` (`SceneController`, `DockingController`, `RulerController`, `TrajectoryController`, `StructureReportBuilder`, `ExportController`) | ~2.400 satırlık God Class'ın 6 sorumluluk odaklı denetleyiciye bölünmesi. |

### 1.3 Mevcut Modüller Arası Bağımlılık Haritası

Kesikli çizgiler (`-.->`) mimari sorunları (VTK sızıntısı, çalışma zamanı gizli import, kullanılmayan bağımlılık veya `__init__.py` atlaması) vurgular.

```mermaid
flowchart LR
    subgraph GUI["Arayuz Katmani"]
        app["app.py (5419 satir)"]
    end

    subgraph CORE["yoda_core (Mevcut Duz Paket)"]
        init["__init__.py (Eager 12 Modul)"]
        constants["constants.py (Leaf)"]
        pdb_io["pdb_io.py (Init Disinda)"]
        structure["structure.py (1281 satir God Module)"]
        selection["selection.py"]
        alignment["alignment.py"]
        structure_align["structure_align.py"]
        sasa["sasa.py"]
        electrostatics["electrostatics.py (Leaf)"]
        meshing["meshing.py"]
        interaction_2d["interaction_2d.py"]
        docking_io["docking_io.py (VTK Sizintisi)"]
        smiles_builder["smiles_builder.py"]
        trajectory["trajectory.py"]
        morphing["morphing.py"]
    end

    subgraph EXT["Dis Kutuphaneler"]
        pyside["PySide6 + pyvistaqt"]
        pyvista["pyvista / VTK"]
        trimesh["trimesh"]
        numsci["numpy + scipy"]
        requests["requests"]
    end

    app --> pyside
    app --> pyvista
    app --> constants
    app --> structure
    app --> selection
    app --> alignment
    app --> structure_align
    app --> meshing
    app --> pdb_io
    app --> sasa
    app --> interaction_2d
    app --> docking_io
    app --> smiles_builder
    app --> trajectory
    app --> morphing

    init --> constants
    init --> structure
    init --> selection
    init --> alignment
    init --> structure_align
    init --> sasa
    init --> electrostatics
    init --> interaction_2d
    init -.->|"Eager VTK yukler"| docking_io
    init --> smiles_builder
    init --> trajectory
    init --> morphing

    structure --> constants
    structure --> numsci
    structure -.->|"Lazy import L1209"| sasa

    docking_io --> constants
    docking_io --> structure
    docking_io -.->|"Viz sizintisi"| meshing
    docking_io -.->|"Core icine VTK"| pyvista

    meshing --> constants
    meshing --> electrostatics
    meshing --> sasa
    meshing --> pyvista
    meshing --> trimesh

    sasa --> constants
    sasa --> numsci
    electrostatics --> numsci
    selection --> constants
    selection --> numsci
    alignment --> constants
    structure_align --> alignment
    structure_align --> constants
    interaction_2d --> constants
    interaction_2d --> numsci
    smiles_builder --> constants
    smiles_builder --> numsci
    trajectory --> structure
    trajectory --> numsci
    morphing --> structure
    morphing --> structure_align
    morphing --> trajectory
    pdb_io --> requests
```

### 1.4 Önerilen Yeni Katmanlı Mimari

```mermaid
flowchart TD
    subgraph UI["yoda_ui (PySide6 + pyvistaqt)"]
        ui_win["windows (Home, Viewer, MSA, Blast, Align)"]
        ui_ctrl["viewer controllers (Scene, Docking, Ruler, Trajectory, Export, Report)"]
        ui_wgt["widgets + dialogs + i18n + theme"]
        ui_wrk["workers (QThreadPool / QRunnable + CancelToken)"]
    end

    subgraph VIZ["yoda_core.viz (Opsiyonel GUI/VTK Katmani)"]
        viz_mesh["meshing (Surface, Cartoon, Spacefill, Lazy Trimesh)"]
        viz_dock["docking_mesh (Pose Stick + Renk Skalasi)"]
        viz_2d["interaction_2d (2D Projeksiyon + SVG)"]
        viz_pal["palettes (RGB Temalari)"]
    end

    subgraph ANA["yoda_core.analysis (Saf NumPy/SciPy)"]
        ana_int["interactions (Tek 3D PLIP Motoru)"]
        ana_sasa["sasa (Shrake-Rupley + BSA)"]
        ana_esp["electrostatics (cKDTree Coulomb + Debye-Huckel)"]
        ana_aln["alignment + structure_align (Gotoh, TM-align, lDDT)"]
        ana_mrp["morphing + ss (DSSP, Ramachandran)"]
        ana_sel["selection (AST + Vektorize Maske)"]
    end

    subgraph GEO["yoda_core.geometry (Paylasilan Primitifler)"]
        geo_prim["primitives (Backbone, Fibonacci, Bonds, Kabsch)"]
        geo_smi["smiles_builder (Pure-Python / Opsiyonel RDKit)"]
    end

    subgraph IO["yoda_core.io (VTK Bagimsiz Okuma/Yazma)"]
        io_fmt["pdb + mmcif + bcif + sdf + pdbqt"]
        io_trj["trajectory_io (PDB/mmCIF/XTC/DCD Streaming)"]
        io_net["fetch (RCSB, AlphaFold, PAE, Gzip)"]
    end

    subgraph MOD["yoda_core.model (Sifir Dis Bagimlilik + NumPy)"]
        mod_str["Structure (SoA float32 coords, bonds, ParseReport)"]
        mod_trj["Trajectory (K x N x 3 Tensor)"]
        mod_cst["constants (Kimyasal Yaricaplar, BLOSUM62)"]
    end

    ui_win --> ui_ctrl
    ui_win --> ui_wgt
    ui_ctrl --> ui_wrk
    ui_wrk --> VIZ
    ui_wrk --> ANA
    ui_wrk --> IO

    VIZ --> ANA
    VIZ --> GEO
    VIZ --> MOD

    ANA --> GEO
    ANA --> MOD

    GEO --> MOD
    IO --> MOD
```

---

## 2. Performans ve Bellek

### 2.1 Büyük Yapılar (>50k–500k Atom) ve Bellek Darboğazları

1. **`electrostatics.py:compute_coulomb_potential` (`L421-467`) — `O(M × N)` Kaba Kuvvet (~1,2 GB Pik Bellek)**:
   - `cutoff=15.0` verilse bile `diff = chunk[:, None, :] - coords[None, :, :]` (`chunk_size=1000`) hesaplanır. 50k yüklü atom × 200k yüzey tepe noktasında `diff` + `dist_sq` + `dist` + `inv_eff` geçici olarak **~1,2 GB RAM** tüketir ve $10^{10}$ işlemle 10–30 sn CPU kilitler. Üstelik `meshing.py:build_mesh` (`L394-408`) bunu `params.color_mode != COL_ESP` olsa dahi **her `REP_SURFACE` derlemesinde** zorunlu çalıştırır.
   - **Çözüm**: `build_mesh` içinde ESP'yi `params.color_mode == COL_ESP or params.compute_esp` koşuluna bağla; `compute_coulomb_potential` içinde halihazırda import edilip kullanılmayan `cKDTree` (`electrostatics.py:14`) ile `query_ball_point` / uzaysal hücre listesi kullanarak karmaşıklığı $O(M \cdot K_{\text{cutoff}})$ seviyesine indir (<50 MB RAM, 100–500x hızlanma).
2. **`meshing.py:surface_mesh` (`L253-284`) — 3,5M Noktalı `k=8` KDTree Sorgusu (~750 MB–1 GB Pik)**:
   - `tree.query(pts, k=8, workers=-1)` (`L272`) 3,5 milyon ızgara noktasında `pts` (84 MB) + `d` (224 MB) + `idx` (224 MB) + `d - r[idx]` (224 MB) ayırır; ayrıca büyük komplekslerde (`extent > 165 Å`, `L265-267`) `spacing >= 1.5 Å` seviyesine düşer.
   - **Çözüm**: Küresel KDTree sorgusu yerine her atomun yerel sınırlayıcı kutusu `[-r_i - pad, +r_i + pad]` üzerine dar-bant (narrow-band) voksel splatting uygula ($O(N \cdot (r/\text{spacing})^3)$).
3. **Atom Başına `dict` Yükü (~700–900 MB vs ~25 MB NumPy SoA)**:
   - CPython 64-bit'te her atom sözlüğü ~1,2–1,8 KB yer kaplar; 500k atomlu bir cryo-EM yapısı ~700–900 MB RAM kullanır. Ayrıca `PDBParser.find_bonds` (`structure.py:302`), `WithinNode.evaluate` (`selection.py:184`), `find_binding_site_residues` (`structure.py:958`), `detect_hydrogen_bonds`, `analyze_structure` (`structure.py:1207`) ve `analyze_pose_contacts` (`docking_io.py:605`) her çağrıda Python döngüsüyle `np.array` yeniden oluşturur.
   - **Çözüm**: NumPy SoA `Structure` veri modeli (`coords: float32[N,3]`) + `selection.py` düğümlerinde `set[int]` yerine `np.ndarray[bool]` maske kullanımı (`NotNode.evaluate` `selection.py:218` `set(range(len(atoms)))` tahsisini kaldırır).
4. **mmCIF 11 Kez Tam Dosya Taraması (`structure.py:parse_mmcif_text` `L537-688`)**:
   - `_read_cif_category` (`structure.py:448`) 11 farklı kategori için tüm `lines` listesini 11 kez baştan sona tarar; satır bazlı regex `_CIF_TOKEN` ve `list[dict[str, str]]` ara tahsisi pik belleği 2x artırır.
   - **Çözüm**: Tek geçişli kategori dağıtıcısı (single-pass dispatcher) ve tırnaksız `_atom_site` satırları için `str.split()` hızlı yolu (~5–10x hızlanma).
5. **Diğer Kritik Çekirdek Darboğazları**:
   - `trajectory.py:compute_pairwise_rmsd` (`L48-63`): `pts[:, None, :, :] - pts[None, :, :, :]` tensörü $O(K^2 \cdot M)$ bellek tüketir (`K=1000, M=500` için **~6 GB**). Gram matrisi `||a||² + ||b||² - 2 a·b` ile ~4 MB'a düşer.
   - `trajectory.py:from_structure_text` (`L234-318`) ve `get_frame_atoms` (`L143-155`): Üçlü ayrıştırma (triple-parse) ve kare başına `N` sözlük derin kopyalama.
   - `morphing.py:interpolate_conformations` (`L369-385`): 58 kare × 50k atom = 2,9M Python dict (~1,5–2,5 GB RAM; `coords_tensor` yalnızca 34,8 MB). PDB yazımını doğrudan `coords` + `topology_atoms` üzerinden akışla (streaming) yap.
   - `meshing.py:polydata_to_trimesh` (`L112-126`) ve `base_colors` (`L74-106`): Her render'da tüm mesh'i `trimesh`'e kopyalayıp `is_watertight`/`volume` tetikler (`L124`); `trimesh` dönüşümünü yalnızca dışa aktarım veya Taubin yumuşatma anına ertele; `colorsys.hsv_to_rgb` döngülerini vektörize et.
   - `sasa.py:compute_atomic_sasa` (`L206-228`) ve `rsa_to_rgb01` (`L475-485`): Atom başına Python döngüsü ve `(N_pts, K, 3)` tahsisi (50k atomda 2–5 sn) -> `rsa_to_rgb01` vektörizasyonu + Shrake-Rupley iç döngüsü için opsiyonel Numba `@njit(parallel=True)`.
   - `structure.py:PDBParser.find_bonds` (`L302`) ve `find_binding_site_residues` (`L958`): `find_bonds` KDTree çiftlerini Python döngüsüyle filtreler; `find_binding_site_residues` `poly_tree = cKDTree(poly_coords)` (`L970`) oluşturur ama **hiç kullanmaz**.
   - `alignment.py:_gotoh` (`L118-221`) ve `structure_align.py:_structure_dp` (`L154-163`): Saf Python DP tabloları `MAX_CELLS=40_000_000` (`alignment.py:18`) sınırında ~1 GB RAM tüketir; `_align_profiles` (`L446-456`) matris çarpımı `prof_a @ BLOSUM62_MAT @ prof_b.T` ile hızlandırılmalıdır.
   - `interaction_2d.py:analyze_ligand_interactions` (`L907-916`): Tüm polimer kalıntıları üzerinde kaba kuvvet döngüsü yerine `cKDTree(prot_coords).query_ball_point` ön filtresi uygulanmalıdır.

### 2.2 Arayüz Donmaları (UI Blocking) ve VTK/Qt Bellek Sızıntıları

- **Ana İş Parçacığını (Main Thread) Kilitleyen Senkron Slotlar**:
  - `ViewerWindow.rebuild_scene()` (`app.py:4406`) -> `build_mesh()` senkron çalışır (yalnızca 35 ms `rebuild_timer` debounce).
  - `ViewerWindow._apply_frame_points()` (`app.py:5334`) -> Önbellek ıskasında (`vtk_pts is None`) `QTimer` oynatma tikinin içinde tam `build_mesh()` çalıştırır.
  - `ViewerWindow.load_pdb_text()` (`app.py:4286`) ve `on_model_changed()` (`L4342`): Ayrıştırma, `find_bonds`, `Trajectory.from_structure_text`, dizi şeridi ve sahne kurulumu senkron.
  - `ViewerWindow.build_structure_report_html()` (`app.py:3736`): `analyze_structure()`, `compute_sasa()`, `detect_non_covalent_interactions()` senkron.
  - `ViewerWindow.render_interactions()` (`app.py:4615`): Önbelleksiz her toggle ve her `rebuild_scene()` çağrısında yeniden hesaplar.
  - `ViewerWindow.render_docking_poses()` (`app.py:5052`), `MorphDialog.generate_morph()` (`L2669-2713`, `processEvents()` yamalı `L2684`), `MSAWindow.run_msa()` (`L1021`), `AlignmentWindow.run_alignment()` (`L1288`), `StructuralAlignmentWindow.run_alignment()` (`L1523`), `LigandDiagramDialog.refresh_diagram()` (`L2209`), `SmilesInputDialog.generate_molecule()` (`L2423`) ve `__main__` içindeki yapay `time.sleep(1.5)` (`app.py:5414`).
- **VTK / Qt Bellek ve Aktör Sorunları**:
  - **Sınırsız VTK önbelleği**: `ViewerWindow._trajectory_vtk_cache` (`app.py:3045`, `L4510`, `L5369`) her ziyaret edilen kare için `vtkDataArray` derin kopyalar, LRU/boyut sınırı yoktur.
  - **Yerinde (In-Place) VTK Nokta Değişimi Tehlikesi**: `_apply_frame_points()` (`L5334`) `inp.GetPoints().SetData(vtk_pts)` çağırarak tüm karelerde özdeş tepe sayısı varsayar; Molecular Surface (`rep=3`) veya değişken mozaikli Cartoon (`rep=0`) modlarında geometriyi bozar/çöker. Ayrıca oynatma sırasında `self.current_mesh` güncellenmediği için kare kaydırdıktan sonra STL dışa aktarımı 0. kareyi yazar.
  - **Widget Patlaması (`SequenceInspectorWidget._rebuild_chain_strip` `app.py:1905-1929`)**: Her kalıntı için 1 `QFrame` + 2 `QLabel` + satır içi CSS (`L1727-1735`) oluşturur (N kalıntı = 3N widget). `QGraphicsView` veya özel `QAbstractScrollArea` + `QPainter` ile tek canvas'a indirgenmelidir.
  - **Tutulan Diyalog/Pencere Referansları**: `_last_report_dialog` (`L3876`), `_last_diagram_dialog` (`L3897`), `_last_morph_dialog` (`L3902`, `L1547`), `_last_smiles_dialog` (`L3943`) ve `HomeWindow.open_*()` (`L901-925`) `Qt.WA_DeleteOnClose` olmadan güçlü referans tutar.
  - **Her Tıklamada O(N) Dizi Tahsisi**: `on_scene_point_picked()` (`app.py:4711`) her seçimde tüm koordinat dizisini yeniden oluşturur; yapı başına `cKDTree` önbelleklenmelidir.
- **Çözüm Stratejisi (`QThreadPool`/`QRunnable` + İptal + Debounce + Önbellek)**:
  - Tüm ağır hesaplamaları (`build_mesh`, `parse_structure_text`, `compute_sasa`, `detect_non_covalent_interactions`, `interpolate_conformations`, `run_msa`) tek bir `ComputeWorker(QRunnable)` + `CancelToken` (jenerasyon sayacı) mimarisine taşı; eski istek sonuçlarını jenerasyon uyuşmazlığında düşür.
  - Slider'lar için 100–150 ms debounce; `detect_non_covalent_interactions` ve `compute_sasa` sonuçlarını yapı hash'ine göre önbellekle; `_trajectory_vtk_cache` için 256 MB / LRU sınırı koy.

---

## 3. Hata ve Eksikler

### 3.1 Kritik Bilimsel ve Sayısal Hatalar

| Dosya : Fonksiyon : Satır | Somut Hata / Kenar Durumu | Etki ve Düzeltme |
|---|---|---|
| `morphing.py:relax_frame_geometry:L165-182` | `dist < 1e-6` iken `dist[zero_mask] = 1e-6`, `vec[zero_mask] = np.random.normal(...) * 1e-3` atanır; `unit_vec = vec / dist[:, None]` normu **~1000x patlar** ve global RNG durumunu kirletir. | Üst üste binen atomlarda koordinat patlaması. `vec` oluşturduktan sonra kendi normuna böl ve yerel `np.random.default_rng(seed)` kullan. |
| `morphing.py:interpolate_conformations` + `match_structure_atoms:L74-131` | `StructuralAligner` zincir A–B hizalasa bile `match_structure_atoms` `matched_chain_a/b` bilgisini yok sayıp ham `(chain, resi, icode, name)` eşler; `len(a)==len(b)` yedek yolu kör indeks eşleştirmesi yapar. | Farklı zincir/numaralamalı konformasyonlarda yanlış atom eşleşmesi. Hizalanmış kalıntı çiftlerini kullan. |
| `morphing.py:relax_frame_geometry:L193-212` | `n_atoms > 400` için sterik çakışma kontrolü sessizce kapanır; altında `(u,v)` ve `(v,u)` çiftleri iki kez sayılır. | Büyük proteinlerde çakışma denetimi yok. `cKDTree.query_pairs` (`i < j`) kullan. |
| `electrostatics.py:AMBER_PARTIAL_CHARGES:L43-49,L92-97` | `ARG` kısmi yük toplamı `+1.00e` yerine **`+1.50e`** (`NH1/NH2=-0.6385`, `NE=-0.3456`); `HIP` toplamı **`+0.93e`**. | Yanlış net yük ve bozuk ESP haritası. AMBER ff99SB/ff14SB değerlerine düzelt. |
| `electrostatics.py:get_partial_charge:L312-322` | `FORMAL_CHARGES`'daki `PO4 (-3)` / `SO4 (-2)` iyonun **her atomuna** uygulanır (`PO4=-15e`, `SO4=-10e`); `is_het and atom in FORMAL_CHARGES` modifiye HETATM kalıntılarındaki (`MSE`, `SEP`, `TPO`) alfa-karbon `CA`'ya **`+2.0e` (Kalsiyum)** atar. | Şiddetli sahte elektrostatik potansiyel. `FORMAL_CHARGES` yalnızca tek-atomlu iyonlar için ve `elem` üzerinden eşlenmeli. |
| `electrostatics.py:assign_charges:L339-342` & `compute_coulomb_potential:L421-467` | `elem` eksikse H-atomu yedek kontrolü standart PDB hidrojenlerini (`H`, `HA`, `HB2`, `HG`, `HE1`) reddeder; `dielectric <= 0` sıfıra bölme üretir. | Eksik hidrojen yükü ve `ZeroDivisionError`. |
| `interaction_2d.py:_ensure_atom_categories:L132,L153` | `nm[:2] in (..., "CA", ...)` (`L153`) kuralı `elem` eksik olduğunda alfa-karbon `CA`'yı **Kalsiyum (`CA`)** sanır. | Polimer omurga atomları inorganik metal sayılır. `structure.py:infer_element` ile birleştir. |
| `interaction_2d.py:project_ligand_2d` vs `analyze_ligand_interactions:L875-877` | `project_ligand_2d` determinizm için PCA eksen işaretlerini çevirir, ancak `analyze_ligand_interactions` `pca_axes`'ı işaret çevirmeden yeniden hesaplar. | `_layout_pocket_residues_radially` (`L686`) cep kalıntılarını ters yöne yerleştirir. Tek `pca_axes` döndür ve paylaş. |
| `interaction_2d.py:_is_salt_bridge_pair:L662` & `L935,L965,L987` | Herhangi bir ligand `O`/`S` atomunu (hatta adında `'O'` geçen `CO`/`HO`) tuz köprüsü sayar; yorum `min(cutoff, 4.0)` derken kod `max(cutoff, 4.0)` (`L935,L965,L987`) yazar; kalıntı başına tek H-bağı sınırlaması bidentat bağları düşürür; hidrofobik temasta en yakın apolar atom yerine en yakın genel atom (polar olabilir) kaydedilir; `TRP` indolu tek 9-atomlu halka sayılır. | Yanlış pozitif tuz köprüsü ve eksik bidentat H-bağları. |
| `selection.py:Lexer.get_next_token:L224,L258-271` | `&` ve `|` `_VALUE_CHAR` içinde olmadığı için `chain A & resi 10` `SelectionError('bad_char')` fırlatır; bağlamsız anahtar kelime çakışması yüzünden `resn ALL`, `resn ION`, `chain OR`, `name NOT` çöker; `ResiNode` (`L114-120`) `resi 52A-55B` aralıklarında ekleme kodlarını sessizce atar; `WithinNode` (`L313-321`) negatif mesafe kabul eder; `_Matcher` (`L56-80`) tırnak soyamaz. | PyMOL-benzeri sorgular beklenmedik şekilde kırılır. |
| `smiles_builder.py:generate_initial_coordinates:L480` | Kopuk SMILES (`.`, örn. tuz/karşı iyon) `shortest_path` matrisinde `np.inf` -> `B` matrisinde `NaN` -> `np.linalg.eigh(B)` **`LinAlgError` çökmesi** üretir. | Tuz içeren SMILES girişleri uygulamayı çökertir. Bağlı bileşenleri ayrı yerleştirip ötele. |
| `smiles_builder.py:_parse_bracket_atom:L277`, `parse:L236-243`, `optimize_geometry:L687` | Atom-map (`[CH3:1]`), `[Fe+++]` (`+1` döner), `[Cu2+]` bozuk ayrışır; hatalı köşeli parantez sessizce `'C'` olur; `@`/`@@` ve `/`/`\` stereokimyası atılır; `sp` alkin H yerleşimi yok (109.5° koyar); burulma/düzlemsellik terimi olmadığı için sübstitüe aromatikler bükülür; vdW kırpma L-BFGS-B gradyan tutarlılığını bozar. | Yanlış 3D ligand geometrisi. |
| `trajectory.py:compute_frame_rmsd:L19-45`, `compute_pairwise_rmsd:L48-63`, `compute_rmsf:L76-85` | Kabsch süperpozisyonu olmadan ham koordinat farkı hesaplanır (küresel öteleme/dönme RMSD/RMSF'yi şişirir); `ref_frame >= K` (`L40`) anlaşılmaz NumPy broadcast hatası verir; `from_models_list` (`L197-200`) eksik atomları `(0,0,0)` orijininde bırakır. | Bilimsel olarak geçersiz RMSD/RMSF. Kabsch ön-hizalaması ekle. |
| `structure.py` (Altloc, mmCIF `_read_cif_category:L448` / `parse_mmcif_text:L537-688`, `format_pdb:L694`, `infer_element`, `NUC3TO1` `L778,L846`, `compute_ramachandran:L894`) | Altloc anahtarı `atom name`'i dışlar, ilk görüleni seçer (yüksek doluluk yerine); mmCIF `#` yorumu `loop_` tablosunu keser; `'?'`/`.` değerleri `label_*`'a düşmez; `infer_element` `CO1` atomunu Kobalt yapar ve `B/Si/Pt/Au` için bağ üretmez; nükleik tek harf `rname[-1]` (`L778,L846`) kullandığından `ADE->E, CYT->T, GUA->A, THY->Y` verir (`NUC3TO1` kullanılmamış); `compute_ramachandran` (`L894`) her `GLY` kalıntısını koşulsuz `'favored'` sayar; `detect_hydrogen_bonds` donör/alıcı polaritesi ve açı kontrol etmez (`O···O` karbonilleri H-bağı sayar). | Ayrıştırma ve biyofizik analiz doğruluğu kritik düzeyde etkilenir. |
| `sasa.py:compute_atomic_sasa:L188,L204` & `compute_sasa:L246,L407-419` | `dist_sq > 1e-12` çakışan altloc atomlarını hariç tutup SASA'yı çift sayar; 2..M modellerine 1. modelin RSA'sı atanır (`L407-415`); nükleik omurga atomları `sidechain_sasa` içine gider (`L283`). | Çoklu model ve altloc içeren yapılarda hatalı SASA/RSA. |
| `meshing.py:base_colors:L88-94` & `cartoon_tubes:L240-243` | `COL_PLDDT` `np.empty` kullandığı için `NaN` B-factor'da ilklendirilmemiş çöp bellek okur; `cartoon_tubes` segment sonundaki tek kalıntılık SS grubunu sessizce düşürür. | Rastgele renk artefaktı ve kopuk şerit ucu. |
| `alignment.py:_gotoh:L118-221`, `rescore:L323`, `MSAAligner.align:L480` & `structure_align.py:kabsch:L25-38`, `align_detailed:L221-228` | `_gotoh` `n==0`/`m==0` iken sonsuz döngüye girer; `rescore` `('-','-')` sütununu boşluk cezasıyla çarpar; boş MSA `StopIteration` fırlatır; `kabsch([])` `LinAlgError`/`ZeroDivisionError` üretir; `align_detailed` iyileştirme (`refine=True`) sonrası `seq_identity`'yi güncellemez. | Uç durumlarda çökme veya bayat metrik. |
| `pdb_io.py` (`L12,L17,L118`) & `docking_io.py` (`L83-84,L251,L468-470,L605`) | `pdb_io.py:118` AlphaFold yanıtında her zaman `pdbUrl` varsayar (büyük yapılarda yalnızca `cifUrl` vardır); `PDB_CODE_RE` (`L12`) 12-karakter wwPDB ID'lerini reddeder. `docking_io.py:83-84` yalnızca kalıntı adı `NA`/`SOD` dışında olan sodyum kayıtlarında `AUTODOCK_TYPE_TO_ELEMENT['NA'] -> 'N'` düşer; `analyze_pose_contacts` (`L605`) polar `HD` + ebeveyn `N/O` çiftini iki kez H-bağı sayar. | AlphaFold büyük protein indirme hatası ve yanlış docking temas sayısı. |

### 3.2 GUI Hataları, Eksik Hata Yakalama ve Durum Senkronizasyonu (State Desync)

1. **Kırık Docking i18n Anahtarları (Canlı UI Hatası)**: `TRANSLATIONS` `'docking_status_empty'`, `'docking_status_loaded'`, `'docking_contacts_info'` (`app.py:197-199,460-462`) tanımlar, ancak `ViewerWindow` var olmayan `'lbl_docking_empty'` (`L3628,5014`), `'lbl_docking_loaded'` (`L3633,4929`) ve `'lbl_docking_contacts'` (`L5132,5136`) anahtarlarını çağırır — arayüzde ham anahtar dizgisi görünür.
2. **Durum Senkronizasyonu (State Desync) Hataları**:
   - `ViewerWindow.load_morph_trajectory()` (`app.py:3916`): `raw_structure_text`, `last_parse_report`, `ruler_selected_atoms`, `selected_indices` alanlarını temizlemez ve `seq_inspector`/`update_sel_values()` yenilemez.
   - `ViewerWindow._apply_frame_points()` (`app.py:5334`): `self.atoms` koordinatlarını günceller ama `selection_actor`, `interactions_actors`, `ruler_actors`, `highlight_actor` ve `silhouette_actor` 0. karede donuk kalır.
   - `ViewerWindow.add_smiles_ligand()` (`app.py:3961-3980`): `self.trajectory` nesnesini geçersiz kılmaz (kare koordinat uzunluğu uyuşmazlığı) ve 26 harf doluysa `'L'` zinciriyle çakışır.
   - `ViewerWindow.on_scene_point_picked()` (`app.py:4711`): Hem cetvel (Ruler) atom seçimini hem de `sync_sequence_to_atom()` ile aktif seçimi koşulsuz tetikler.
   - `ViewerWindow.render_docking_poses()` (`app.py:5052`): `self.selected_indices`'i üzerine yazar ama `current_selection_string` / `lbl_cmd_log` güncellemez.
   - `ViewerWindow.toggle_background()` (`app.py:4196`): `silhouette_actor` rengini günceller ama ESP skaler çubuğu metin rengini güncellemez.
   - `BlastWindow.update_language()` (`L1142`) çalışan durumu boşa sıfırlar; `StructuralAlignmentWindow.update_language()` (`L1458`) zincir seçimini Auto'ya sıfırlar; `SmilesInputDialog` (`L2419,2448,2451`) EN modunda Türkçe hata gösterir.
3. **`QThread` Yaşam Döngüsü, Yarış Durumları ve Qt6 Uyumsuzluğu**:
   - `FetchWorker.finished` (`app.py:707`) ve `BlastWorker.finished` (`L731`) Qt'nin yerleşik `QThread.finished` sinyalini gölgeler (`result_ready` olarak yeniden adlandırılmalı).
   - `ViewerWindow.fetch_pdb()` (`L4249-4263`), `StructuralAlignmentWindow.fetch_pdb()` (`L1471-1491`), `MorphDialog._fetch_pdb()` (`L2627-2667`) ve `BlastWindow.cancel_blast()` (`L1163-1169`) çalışan iş parçacığını iptal edip beklemeden yeni `QThread` üzerine yazar.
   - Kullanımdan kaldırılmış `exec_()` çağrıları (`app.py:1551,3913,3957`) `.exec()` yapılmalı; `app.py:3045`'teki tanımsız `Any` tip açıklaması için `from typing import Any` eklenmelidir.
4. **Yakalanmayan Dosya I/O (`OSError`) ve Sessiz `except Exception: pass`**:
   - `open()`/`write()` çağrıları `try/except` koruması olmadan çalışır: `MSAWindow.export_clustal/fasta` (`L1063,1070`), `StructuralAlignmentWindow.open_file/save_aligned_pdb/save_alignment_tsv` (`L1498,1555,1563`), `LigandDiagramDialog.save_svg/save_png` (`L2249,2280` — ayrıca `image.save()` dönüş bool'u yok sayılır), `MorphDialog._open_file` (`L2612`), `ViewerWindow.open_file_dialog/load_pdbqt_file` (`L4282,4877`).
   - 20+ sessiz `except Exception: pass` bloğu (örn. `app.py:4283` `Trajectory.from_structure_text` hatasını yutar, `app.py:4516,4564,4725`, `meshing.py:384-393`, `docking_io.py:605-606`) yapılandırılmış `logging` + kullanıcı bildirimiyle değiştirilmelidir.

---

## 4. Bilimsel ve Alan Odaklı Geliştirmeler

1. **Yeni Dosya Formatları (`yoda_core/io`)**:
   - **BinaryCIF (`.bcif`)** ve saydam **`.gz` açma** (RCSB büyük cryo-EM yapıları için zorunlu).
   - **PQR** (özel kısmi yük ve yarıçaplarla doğrudan ESP/SASA girişi), **SDF / MOL2 (V2000/V3000)** (bağ derecesi ve formal yük korunumlu küçük moleküller).
   - **İkili MD Yörüngeleri ve Topolojiler**: `.xtc`, `.trr`, `.dcd`, `.nc` + `.gro`, `.psf`, `.prmtop` (akışlı okuma / opsiyonel `mdtraj` veya saf Python XTC/DCD okuyucu); AutoDock4 `.dlg`; **AlphaFold PAE JSON** (Predicted Aligned Error ısı haritası).
   - `smiles_builder.py` için opsiyonel **RDKit** arka ucu (ETKDGv3 + MMFF94/UFF + tam stereokimya), mevcut saf Python motoru yedek olarak korunarak.
2. **Yapısal Meta Veri Korunumu (`structure.py` -> `yoda_core/model`)**:
   - `altloc` (çoklu konformer seçimi ve en yüksek `occupancy` varsayılanı), `occupancy`, `formal_charge`, `segid`, `ANISOU`.
   - `CONECT` / `_struct_conn` (açık kovalent, metal koordinasyonu ve disülfid bağları), `SSBOND`, `LINK`, `MODRES`.
   - `CRYST1` / `_cell` / `_symmetry` birim hücre bilgisi, **Biyolojik Montaj (`REMARK 350` / `_pdbx_struct_assembly_gen`)** üretimi, `SEQRES` / `_entity_poly_seq` (çözülmemiş döngü boşluklarının `SequenceInspectorWidget`'ta gösterimi).
3. **Yüzey, Elektrostatik ve SASA (`meshing.py`, `electrostatics.py`, `sasa.py`)**:
   - **Solvent-Excluded Surface (SES / Connolly)**: Mevcut `probe=0.0` VDW eş-yüzeyine (`meshing.py:surface_mesh`) ek olarak voksel EDT açma/kapama veya Gauss moleküler yüzeyi.
   - **Debye-Hückel ve APBS/pKa**: `electrostatics.py:compute_coulomb_potential` içine hemen iyonik perdeleme $\exp(-\kappa r)/(\varepsilon r)$ ($\kappa = \sqrt{I}/3.04\ \text{\AA}^{-1}$) eklenmesi; orta vadede opsiyonel `pdb2pqr`/`propka` pH-bağımlı protonasyon (HIS tautomeri, N/C-uçları) ve Gasteiger/AM1-BCC ligand kısmi yükleri (şu an `0.0`).
   - **SASA**: Protein-protein ve protein-ligand arayüzleri için **$\Delta\text{SASA}$ / Gömülü Yüzey Alanı (BSA)**, nükleik asit omurga ayrımı ve örtük-H ProtOr yarıçapları.
4. **PLIP Seviyesi Etkileşim Analizi ve 2D Kimyasal Çizim (`interaction_2d.py` -> `analysis/interactions.py`)**:
   - H-bağı açısal geometrisi ($\text{D–H}\cdots\text{A} \ge 120^\circ$ veya ağır-atom sözde-açısı) ve kalıntı başına çoklu/bidentat H-bağı.
   - **Halojen bağları** ($\text{C–X}\cdots\text{Y}$, $X=\text{Cl/Br/I}$, $\ge 140^\circ$), **$\pi$-katyon**, **metal koordinasyonu** (`ZN/MG/FE/CA`) ve **su köprüleri**.
   - `TRP` indolünü 5+6 halkaya bölme, $\pi$-istiflemede yanal kayma (lateral offset) filtresi ve bağlantı tabanlı iyonize grup tuz köprüsü tespiti.
   - 2D diyagramlarda 3D bağ uzunluğu/düzlemsellikten **bağ derecesi (çift/üçlü/aromatik Kekulé)** çıkarımı.
5. **Hizalama, Morfing ve Yapı Doğrulama (`structure_align.py`, `morphing.py`, `alignment.py`)**:
   - **Hizalama**: Düşük özdeşlikli (<%20) homologlar için dizi-bağımsız TM-align tohumları (gapless threading + SS DP + parça tohumları); `TM_A` ve `TM_B`, **GDT-TS**, süperpozisyon-bağımsız **lDDT**, çoklu zincir/oligomer hizalama.
   - **İkincil Yapı ve Doğrulama**: `assign_ss_from_ca` yerine Kabsch-Sander **DSSP** (`G/I/T/S` durumları); etkileşimli **Ramachandran ($\phi/\psi$) grafiği** (`PRO`/`GLY`/`pre-PRO` havzalarıyla) ve **Clashscore** hesaplaması.
   - **Morfing ve Dizi Hizalama**: İç koordinat (burulma açısı) veya ENM-güdümlü morfoloji (Kartezyen halka büzülmesini gidermek için); `alignment.py` için yarı-global mod, BLOSUM45/80, PAM250 ve Neighbor-Joining + Henikoff ağırlıklandırma.
6. **Dışa Aktarım Boru Hattı ve GUI'ye Bağlanmamış Mevcut Analitikler**:
   - `app.py`'de import edilip arayüze hiç bağlanmamış `compute_dihedral` (`L58`), `compute_pairwise_rmsd` (`L96`), `compute_radius_of_gyration` (`L97`), `compute_rmsf` (`L98`) fonksiyonlarını hemen **4-atomlu Dihedral/Torsiyon cetvel moduna** (`combo_ruler_mode`) ve **Yörünge Analiz Paneline** (RMSD/Rg/RMSF/2D matris grafikleri + kütle ağırlıklı Rg + Kabsch hizalama) bağla.
   - **Yeni Yazıcılar ve Dışa Aktarımlar**: mmCIF yazıcı (>99.999 atom / çok karakterli zincir için), SDF/MOL2/PDBQT yazıcı, `ViewerWindow`'dan temizlenmiş yapı/seçim/SMILES kompleksi/docking pozu kaydetme, `TrajectoryPlayerBar`'dan **MP4/GIF animasyon** dışa aktarımı, `show_structure_report()` (`L3862`) için HTML/PDF/CSV, `BlastWindow` (`L1080`) için TSV + *"Hit'i 3D Görüntüleyicide Aç"*, `AlignmentWindow` (`L1192`) için FASTA/Clustal dışa aktarımı.

---

## 5. Kullanıcı Deneyimi (UX/UI)

1. **Klavye Kısayolları (`BaseAppWindow` `L930`, `ViewerWindow` `L2992`, `TrajectoryPlayerBar` `L2801`)**:
   - Şu an sıfır `QKeySequence`/`setShortcut` tanımlıdır. Eklenecek temel kısayollar: `Ctrl+O` (Dosya Aç), `Ctrl+S` (Yapı/Görüntü Kaydet), `Space` (Yörünge Oynat/Duraklat), `Left`/`Right` (Önceki/Sonraki Kare), `R` (Kamerayı Sıfırla), `Esc` (Seçimi ve Cetveli Temizle), `Ctrl+1..4` (Hazır Görünüm Presetleri).
2. **Aşırı Yüklü Tek Yan Çubuğun Bölünmesi (`ViewerWindow.setup_ui`)**:
   - Tek dikey `QScrollArea` içinde üst üste yığılı 10 `QGroupBox` paneli 4 sekmeli (`QTabWidget`) veya katlanabilir akordeon yapıya bölünmeli: **Görünüm (Render)**, **Seçim & Dizi**, **Analiz & Etkileşim**, **Docking & Yörünge**.
3. **Açık 3D Tıklama Modu (Inspect / Select / Measure)**:
   - `on_scene_point_picked()` (`app.py:4711`) şu an her tıklamada hem cetvel ölçümü başlatıyor hem de aktif seçimi eziyor. Üst araç çubuğuna 3 konumlu mod seçici (**İncele**, **Seç**, **Ölç**) eklenmeli.
4. **Çoklu Temsil Katmanları (Per-Selection Multi-Representation)**:
   - `rebuild_scene()` (`app.py:4406`) tüm yapıya tek temsil ve tek renk modu uygular. Seçim bazlı katman listesi (örn. Polimer = Cartoon, Ligand/Cep = Ball & Stick, Bağlanma Cebi = %35 saydam Surface) eklenmelidir.
5. **Eksik 3D Görselleştirme Denetimleri**:
   - Z-clipping düzlemleri (ön/arka dilimleme — slabbing), yüzey opaklık kaydırıcısı, 3D sahne içi metin etiketleri (`add_point_labels` — cetvel ölçümleri şu an yalnızca yan panelde), Ortografik/Perspektif kamera geçişi, B-factor/pLDDT/SASA için skaler renk çubuğu (scalar bar) ve `export_image()` (`L5163`, sabit `export_scale=2`) için DPI/çözünürlük ve saydam arka plan seçeneği.
6. **İş Akışı Hızlandırmaları ve Hızlı Düzeltmeler**:
   - **Sürükle-Bırak (Drag & Drop)**: `ViewerWindow` ve `StructuralAlignmentWindow` için `.pdb`/`.cif`/`.pdbqt` `dragEnterEvent`/`dropEvent`.
   - **Pencere İçi Dil Değiştirici**: Tüm pencereler `update_language()` desteklediği halde `combo_lang` yalnızca `HomeWindow`'da (`L881`) vardır; `BaseAppWindow` menüsüne taşınmalı.
   - **İlerleme Çubuğu ve İptal Düğmesi**: Ağır hesaplamalar (`rebuild_scene`, `generate_morph`, `run_msa`, `show_structure_report`) ve `FetchWorker` (`L4249`, `L1471`, `L2627`) için durum çubuğunda `QProgressBar` + iptal düğmesi.
   - **Belirsiz Oynatıcı Simgesi**: `TrajectoryPlayerBar` hem `btn_play` hem `btn_step_fwd` (`L2856`) için `"▶"` kullanır; ileri adım `"⏭"` veya `"▸|"` yapılmalıdır.

---

## 6. Test, Paketleme ve Dağıtım

### 6.1 Test Paketi Durumu ve Kapsam Boşlukları

- **Mevcut Durum**: `235 passed, 0 failed, 0 skipped` (27,71 sn sıcak / 37,39 sn soğuk; Python 3.12.4, pytest 9.1.1). Dokümantasyon sayıları bayattır (`README.md:32` 155, `ANALYSIS_REPORT.md:4` 151, git `a3482a2` 160).
- **En Yavaş Testler**: `test_large_structure_spacefill_is_fast_enough` (4,79 sn), `test_viewer_window_opens_and_renders_all_modes_without_actor_leaks` (3,69 sn), `test_rapid_hover_no_vtk_actor_leak_and_no_rebuild` (1,40 sn).
- **Kritik Boşluklar**:
  1. **Canlı Ağ Çağrıları (CI Kırıcı)**: `test_sasa.py:107,258` ve `test_sequence_inspector.py:114` soğuk önbellekte canlı RCSB'den `fetch_structure("1CRN")` çağırır — yerel `tests/fixtures/1CRN.pdb` ile değiştirilmelidir.
  2. **Test Edilmeyen GUI / Worker / Export Akışları**: `FetchWorker` (`app.py:706`) ve async fetch handler'ları (`L1480,2681,4249-4271`), `BlastWorker` (`L730`) ve `BlastWindow.run_blast`/`on_blast_error` (`L1144-1175`), `ViewerWindow.export_mesh` (`L5142`, STL/OBJ/PLY), `ViewerWindow.export_image` (`L5163`, PNG/SVG), `MSAWindow.export_clustal/fasta` (`L1058-1078`), `StructuralAlignmentWindow.save_aligned_pdb/tsv` (`L1553-1570`), `closeEvent` iş parçacığı kapanışı (`L1182,1338,2487,3057`), `open_file_dialog`/`open_pdbqt_dialog` (`L4272,4866`).
  3. **Ölçek / Stres Testleri**: Yalnızca 20k atom Spacefill test edilmektedir (`test_meshing.py:132`). >20k–50k atom için `REP_SURFACE` (marching cubes + Taubin), `REP_CARTOON`, `compute_sasa`, `compute_coulomb_potential`, `find_bonds`, `parse_mmcif_text` ve 100+ kare yörünge testleri eklenmelidir.
  4. **Test Hijyeni**: Session `qapp` fixture'ı 9 ayrı test dosyasında kopyalanmış (`test_gui_app.py:11`, `test_docking_io.py:29`, `test_electrostatics.py:18`, `test_morphing.py:303`, `test_phase4.py:34`, `test_sasa.py:28`, `test_sequence_inspector.py:30`, `test_smiles_builder.py:21`, `test_trajectory_player.py:32`) ve `test_interaction_2d.py:328`'de satır içi yaratılmıştır -> `tests/conftest.py`'ye taşınmalı. `test_meshing.py:42` parametrik matrisine `COL_ESP` ve `COL_SASA` eklenmeli; `test_structure.py:100` (`'x' and 0` yazım hatası) ve `L194-199` (yinelenen import) temizlenmeli; `pytest` işaretçileri (`gui`, `slow`, `network`) + `pytest-cov` eklenmelidir.

### 6.2 Bağımlılık Yönetimi

- `requirements.txt` (`L1-8`) üst sınır olmadan `>=` kullanır ve kilit dosyası (lockfile) yoktur; yerel ortam şimdiden ana sürüm kayması yaşamıştır (`trimesh 5.0.0`, `numpy 2.2.6`, `PySide6 6.11.2`, `vtk 9.6.2`).
- `pytest>=8.0.0` (`requirements.txt:8`) çalışma zamanı bağımlılıklarında kalmıştır.
- `app.py:41` doğrudan `vtkmodules.util.numpy_support` import eder ancak `vtk` açıkça beyan edilmemiştir.
- `yoda_studio.spec` (`L18-21,31-34`) kod tabanında hiç kullanılmayan `matplotlib` ve `PIL` paketlerini toplar.
- **Çözüm**: Modern `pyproject.toml` (`requires-python = ">=3.10"` — PEP 604 `X | Y` sözdizimi gereği) oluştur; temel çekirdeği (`numpy`, `scipy`, `requests`) hafif tut, GUI/3D paketlerini `[gui]` (`PySide6`, `pyvista`, `pyvistaqt`, `vtk`, `trimesh`), test/lint araçlarını `[dev]` (`pytest`, `pytest-cov`, `ruff`, `mypy`) ve opsiyonel kimya motorunu `[chem]` (`rdkit`) extras'larına ayır; `uv.lock` veya `requirements.lock` üret.

### 6.3 PyInstaller Paketleme ve Dağıtım (`yoda_studio.spec`)

- **1,26 GB Şişkinlik (`dist/YodaStudio/`: 1.262,03 MB / 6.367 dosya)**:
  - `yoda_studio.spec:53` yalnızca `['tkinter']` hariç tutar. Global Python 3.12 ortamından derlendiği için **600+ MB tamamen kullanılmayan paket** sızmıştır: `torch` (312,58 MB), `cv2` (139,26 MB), `transformers` (42,44 MB), `libx265` (21,62 MB), `sklearn` (13,85 MB), `pandas` (12,54 MB), `PIL` (12,45 MB), `matplotlib` (12,07 MB), `skimage` (10,24 MB), `pygame` (7,01 MB), `tokenizers` (6,77 MB), `lxml` (6,71 MB).
  - `yoda_studio.spec:24` tüm VTK'yi (`'vtkmodules.all'` -> `vtk.libs` 264,30 MB + `vtkmodules` 41,70 MB) zorla dahil eder; `yoda.png` (`L9`) ikon kullanımı için 2,90 MB boyutundadır.
  - **Hedef**: Temiz sanal ortamda (venv) derleme + kullanılmayan `matplotlib`/`PIL` kaldırma + seçici VTK alt modülleri ile paketi **~250–350 MB** bandına çek.
- **Derleme ve Dağıtım Riskleri**:
  - `yoda_studio.spec:13-21,41-44` içindeki `except Exception: pass` blokları eksik veri/alt modül hatalarını sessizce gizler.
  - Eksik açık hidden imports: `scipy.optimize`, `scipy.sparse.csgraph` (`smiles_builder.py:17-18`), `PySide6.QtOpenGLWidgets`.
  - `upx=True` (`L69,85-86`, `upx_exclude=[]`) Qt6/VTK/VC++ DLL'lerini bozma ve Windows Defender yanlış pozitif riski taşır -> `upx=False` yap.
  - İmzasız ikili (`codesign_identity=None` `L75`), eksik Windows `version=` kaynak bilgisi (`L61-78`), kurulum paketi (Inno Setup / NSIS / MSIX) ve PyPI/Conda dağıtımı eksiktir.

### 6.4 Depo Hijyeni ve CI/CD

- **Gizlilik ve Şişkinlik Riskleri**:
  - Takipsiz `_antigravity_arsiv.zip` (**9,97 MB**, 1.040 girdi) ham AI oturum dökümlerini (`transcript.jsonl`) içerir — depodan hemen kaldırılmalı.
  - Takipsiz `YODA_STUDIO_FULL_CONTEXT.txt` (326 KB), bayat `Yoda_Studio_Codebase.zip` (97 KB) ve 1,53 GB yerel `build/` + `dist/` klasörleri.
  - `README.md:5` kişisel yerel dosya yolu (`file:///c:/Users/akere/.../ANALYSIS_REPORT.md`) içerir.
  - Sürüm tutarsızlığı: `README.md:1` (v3.1), `ANALYSIS_REPORT.md:1` (v3.0 Final), git `a3482a2` (v3.2), `yoda_core/__init__.py` (`1.8.0`), `pdb_io.py:17` (`1.1`) -> tek `VERSION` dosyası ve `CHANGELOG.md` standardına geçilmeli.
- **`.gitignore` ve CI/CD**:
  - `.gitignore` (`L11,17`) yinelenen `build/` girdisi temizlenmeli; `*.zip`, `*_FULL_CONTEXT.txt`, `*.pyd`, `*.dll`, `.ruff_cache/`, `.mypy_cache/` eklenmeli.
  - `.github/workflows/ci.yml`: Linux (offscreen Qt) + Windows matrisinde `ruff check`, `mypy`, `pytest -m "not network"` ve temiz venv PyInstaller smoke testi çalıştırılmalı.

---

## 7. Önceliklendirilmiş Yol Haritası

### 7.1 Hızlı Kazanım (Quick Wins)

| # | Somut Hedef (Dosya / Fonksiyon) | Tahmini Efor | Etki Derecesi |
|---|---|---|---|
| QW-1 | **Kritik sayısal/kimyasal bug düzeltmeleri**: `electrostatics.py` (`ARG` L43–49 / `HIP` L92–97 yükleri, `PO4`/`SO4`/`CA` HETATM L312–322), `morphing.py:relax_frame_geometry` (1000x vektör patlaması L165–182), `interaction_2d.py` (`CA`->Kalsiyum L153, PCA işaret eşitleme L875–877, `min(cutoff, 4.0)` L935/965/987), `smiles_builder.py` (kopuk `.` SMILES `LinAlgError` L480). | Düşük (4–6 saat) | **Kritik** |
| QW-2 | **Gereksiz ESP hesaplamasını kapatma**: `meshing.py:build_mesh` (`L394-408`) içinde Coulomb ESP'yi `params.color_mode == COL_ESP` koşuluna bağla ve `trimesh` dönüşümünü (`L112-126,L382`) yalnızca export/Taubin anına ertele. | Düşük (2–3 saat) | **Kritik** |
| QW-3 | **Canlı GUI bug'ları ve Qt6 hijyeni**: `app.py` kırık docking i18n anahtarlarını düzelt (`L3628,3633,4929,5014,5132,5136`), `exec_()` -> `exec()` (`L1551,3913,3957`), `FetchWorker`/`BlastWorker` `finished` sinyalini yeniden adlandır (`L707,731`), `time.sleep(1.5)` kaldır (`L5414`), `TrajectoryPlayerBar` ileri adım simgesini düzelt (`L2856`), `open()`/`write()` çağrılarına `try/except OSError` ekle. | Düşük (4–6 saat) | **Yüksek** |
| QW-4 | **Selection ve Parser hızlı düzeltmeleri**: `selection.py` `&`/`|` operatörleri (`L224`) ve tırnak soyma (`L56-80`); `structure.py` `NUC3TO1` kullanımı (`L778,846`), mmCIF `#` yorumu (`L448`) ve `'?'` fallback (`L537-688`); `pdb_io.py` AlphaFold `cifUrl` fallback (`L118`). | Düşük (4–6 saat) | **Yüksek** |
| QW-5 | **Depo hijyeni ve çevrimdışı testler**: `_antigravity_arsiv.zip` ve kişisel `README.md:5` yolunu temizle, `.gitignore` güncelle, `test_sasa.py:107,258` ve `test_sequence_inspector.py:114` için yerel `1CRN.pdb` fixture ekle, `qapp` fixture'ını `tests/conftest.py`'de tekilleştir. | Düşük (2–4 saat) | **Yüksek** |
| QW-6 | **PyInstaller temiz venv derlemesi**: `yoda_studio.spec` içinden kullanılmayan `matplotlib`/`PIL` çıkar, `upx=False` yap, eksik `scipy`/`QtOpenGLWidgets` hidden import'larını ekle ve izole venv'de derleyerek 1,26 GB -> ~300 MB indir. | Düşük (3–4 saat) | **Yüksek** |
| QW-7 | **Temel UX kısayolları ve mevcut analitiklerin bağlanması**: `app.py`'de klavye kısayolları (`Ctrl+O`, `Space`, `Left/Right`, `R`, `Esc`), sürükle-bırak, pencere içi dil değiştirici ve halihazırda import edilen `compute_dihedral` (`L58`) için 4-atomlu Dihedral cetvel modu. | Düşük (4–6 saat) | **Orta** |

### 7.2 Orta Vadeli

| # | Somut Hedef (Dosya / Fonksiyon) | Tahmini Efor | Etki Derecesi |
|---|---|---|---|
| MV-1 | **ESP ve Yüzey Performans Optimizasyonu**: `electrostatics.py:compute_coulomb_potential` (`L421-467`) `cKDTree` uzaysal sorgu + Debye-Hückel iyonik perdeleme; `meshing.py:surface_mesh` (`L253-284`) dar-bant voksel splatting; `structure.py:parse_mmcif_text` (`L537-688`) tek geçişli ayrıştırıcı; `trajectory.py:compute_pairwise_rmsd` (`L48-63`) Gram matrisi + Kabsch ön-hizalama. | Orta (3–5 gün) | **Kritik** |
| MV-2 | **Asenkron Hesaplama Altyapısı ve State Desync Giderimi**: `ViewerWindow` (`rebuild_scene`, `load_pdb_text`, `build_structure_report_html`, `render_interactions`, `render_docking_poses`) ve `MorphDialog`/`MSAWindow` için `QThreadPool`/`QRunnable` + `CancelToken` + `QProgressBar`; `load_morph_trajectory`, `_apply_frame_points`, `add_smiles_ligand` state desync düzeltmeleri ve 256 MB LRU `_trajectory_vtk_cache`. | Orta (4–6 gün) | **Kritik** |
| MV-3 | **`yoda_core` Paket Ayrıştırması ve VTK İzolasyonu**: `docking_io.py:build_pose_stick_mesh` (`L531`) -> `yoda_core/viz/`; `yoda_core/__init__.py` PEP 562 lazy export; `structure.py` (1.281 satır) -> `io/pdb.py`, `io/mmcif.py`, `analysis/interactions.py`, `geometry/primitives.py`; `pyproject.toml` (`[gui]`/`[dev]` extras + lockfile). | Orta (4–6 gün) | **Yüksek** |
| MV-4 | **`app.py` Modülerleştirme ve Yan Çubuk Yeniden Tasarımı**: 5.419 satırlık `app.py`'yi `yoda_ui/` altına böl (`i18n`, `theme`, `workers`, `windows`, `widgets`, `dialogs`, `ViewerWindow` -> 6 controller); 10 `QGroupBox`'lık yan çubuğu 4 sekmeli yapıya geçir; açık 3D seçim modu (Inspect / Select / Measure) ekle. | Orta (5–7 gün) | **Yüksek** |
| MV-5 | **Yörünge Analiz Paneli ve Dışa Aktarım Boru Hattı**: `compute_rmsf`, `compute_radius_of_gyration`, `compute_pairwise_rmsd` için etkileşimli grafikler; mmCIF/PDB/SDF dışa aktarım yazıcıları; `TrajectoryPlayerBar` MP4/GIF animasyon kaydı; `show_structure_report` HTML/PDF/CSV ve `BlastWindow` TSV + 3D açma; 3D etiketler, Z-clipping, opaklık ve kamera modu. | Orta (4–6 gün) | **Yüksek** |
| MV-6 | **CI/CD ve Test Kapsamı Genişletme**: `.github/workflows/ci.yml` (`ruff`, `mypy`, `pytest`), `FetchWorker`/`BlastWorker`/`export_mesh`/`export_image`/`closeEvent` birim testleri, >20k atom yüzey/SASA/ESP performans regresyon testleri ve `SequenceInspectorWidget` (`L1905-1929`) sanal `QPainter` şeridine geçiş. | Orta (3–4 gün) | **Orta** |

### 7.3 Büyük Özellikler

| # | Somut Hedef (Dosya / Fonksiyon) | Tahmini Efor | Etki Derecesi |
|---|---|---|---|
| BF-1 | **NumPy SoA `Structure` Veri Modeli ve Tam Meta Veri Korunumu**: `list[dict]` yapısının tüm `yoda_core` genelinde `Structure` (`coords: float32[N,3]`, `altloc`, `occupancy`, `formal_charge`, `CONECT`, `CRYST1`, `REMARK 350` biyolojik montaj, `SEQRES`) ile değiştirilmesi; 500k atomlu cryo-EM yapılarında RAM kullanımının ~800 MB'dan ~25 MB'a indirilmesi ve vektörize `SelectionEngine`. | Yüksek (2–3 hafta) | **Kritik** |
| BF-2 | **Çoklu Temsil Katmanlama Motoru (Per-Selection Multi-Layer Scene)**: `ViewerWindow` / `SceneController` üzerinde PyMOL/ChimeraX tarzı seçim bazlı temsil katmanları (örn. protein Cartoon + ligand Ball&Stick + cep saydam SES yüzey + 3D etkileşim etiketleri) ve donanım hızlandırmalı yörünge güncellemesi. | Yüksek (1,5–2 hafta) | **Yüksek** |
| BF-3 | **PLIP Seviyesi Etkileşim Motoru ve Gelişmiş 2D Diyagramlar**: `yoda_core/analysis/interactions.py` içinde H-bağı açısı, bidentat bağlar, halojen bağı, $\pi$-katyon, metal koordinasyonu, su köprüleri, bölünmüş `TRP` 5+6 halkası, yanal kaymalı $\pi$-istifleme ve `interaction_2d.py` içinde bağ derecesi (Kekulé çift/üçlü bağ) çizimi. | Yüksek (1,5–2 hafta) | **Yüksek** |
| BF-4 | **Yeni Formatlar, MD Yörüngeleri ve Opsiyonel RDKit/APBS Entegrasyonu**: BinaryCIF (`.bcif`), `.gz`, PQR, SDF/MOL2, ikili MD yörüngeleri (`.xtc`/`.dcd`/`.trr` + `.gro`/`.psf`/`.prmtop`), AlphaFold PAE JSON, SES (Connolly) yüzeyi, Kabsch-Sander DSSP, opsiyonel `rdkit` (ETKDGv3/MMFF94) ve `pdb2pqr`/`APBS` köprüsü. | Yüksek (2–3 hafta) | **Yüksek** |
| BF-5 | **Gelişmiş Yapısal Hizalama, İç-Koordinat Morfing ve Doğrulama Paketi**: `structure_align.py` için dizi-bağımsız TM-align tohumları, GDT-TS, lDDT, çoklu zincir hizalama ve PCA; `morphing.py` için burulma açısı / ENM morfolojisi; etkileşimli Ramachandran grafiği ve Clashscore doğrulama paneli. | Yüksek (2 hafta) | **Orta** |
| BF-6 | **Profesyonel Dağıtım ve Kurulum Hattı**: Kod imzalı Windows kurulum paketi (Inno Setup / MSIX), Windows sürüm meta verisi, otomatik güncelleme denetimi, PyPI (`yoda-core`) ve Conda-forge paketleme boru hattı. | Yüksek (1–1,5 hafta) | **Orta** |
