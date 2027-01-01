<p align="center">
  <img src="yoda.png" alt="Yoda Studio Logosu" width="180" />
</p>

<h1 align="center">Yoda Studio</h1>

<p align="center">
  <strong>Açık Kaynaklı Biyomoleküler 3B Görselleştirme, Yapısal Biyoinformatik, Moleküler Yerleştirme ve Yörünge Analiz Platformu</strong>
</p>

<p align="center">
  <a href="README.md">English</a> &nbsp;|&nbsp; <b>Türkçe</b>
</p>

<p align="center">
  <a href="https://github.com/keremuysal/yoda-studio/releases/tag/v3.1.0"><img src="https://img.shields.io/badge/sürüm-v3.1.0-2ea043?style=flat-square" alt="Sürüm v3.1.0"></a>
  <a href="https://pypi.org/project/yoda-studio/"><img src="https://img.shields.io/pypi/v/yoda-studio?style=flat-square&color=3776AB" alt="PyPI yoda-studio"></a>
  <a href="https://doi.org/10.5281/zenodo.25729465"><img src="https://zenodo.org/badge/1422271091.svg" alt="DOI 10.5281/zenodo.25729465"></a>
  <img src="https://img.shields.io/badge/python-3.10%2B-3776AB?style=flat-square&logo=python&logoColor=white" alt="Python 3.10+">
  <img src="https://img.shields.io/badge/Arayüz-PySide6%20%2B%20PyVista-41CD52?style=flat-square" alt="PySide6 + PyVista">
  <a href="LICENSE"><img src="https://img.shields.io/badge/lisans-MIT-blue?style=flat-square" alt="MIT Lisansı"></a>
  <img src="https://img.shields.io/badge/i18n-EN%20%7C%20TR-8957e5?style=flat-square" alt="i18n EN | TR">
  <a href="https://youtu.be/CXwzsUqPJEQ"><img src="https://img.shields.io/badge/YouTube-5dk%20Tan%C4%B1t%C4%B1m-FF0000?style=flat-square&logo=youtube&logoColor=white" alt="YouTube 5dk Tanıtım"></a>
</p>

---

**Yoda Studio**; 3B biyomoleküler görselleştirme, biyofiziksel analiz, yapısal ve dizi hizalama, moleküler yerleştirme (docking) inceleme, konformasyonel geçiş (morphing) ve yayın/3B baskı çıktıları üretimi için geliştirilmiş çapraz platform bilimsel masaüstü yazılımı ve Qt'den bağımsız Python çekirdek kütüphanesidir (`yoda_core`).

**PySide6**, **PyVista / VTK**, **NumPy** ve **SciPy** üzerine inşa edilen Yoda Studio; yapısal biyologlar, biyoinformatikçiler, tıbbi kimyacılar ve öğrenciler için hızlı, tepkisel ve bulut bağımlılığı olmayan modern bir masaüstü deneyimi sunar.

---

## Video Tanıtım

<p align="center">
  <a href="https://youtu.be/CXwzsUqPJEQ">
    <img src="docs/assets/youtube_thumb_tr.png" alt="Yoda Studio v3.1.1 5 Dakikalık YouTube Tanıtım Videosu" width="640" />
  </a>
  <br>
  <strong><a href="https://youtu.be/CXwzsUqPJEQ">▶ 5 Dakikalık Tam Tanıtımı İzle (TR)</a></strong>
  &nbsp;•&nbsp;
  <a href="https://youtube.com/shorts/r1XKjAc_2ek">⚡ 60 sn YouTube Shorts (TR)</a>
  &nbsp;•&nbsp;
  <a href="https://youtu.be/S9LoJICyt6A">🇬🇧 5-Minute English Tour</a>
</p>

---

## Görsel Vitrin

<p align="center">
  <img src="docs/assets/demo_turntable.gif" alt="Yoda Studio 3B Görünüm — SARS-CoV-2 Ana Proteaz (6LU7)" width="540" />
  <br>
  <em>Yoda Studio'da SARS-CoV-2 Ana Proteaz (PDB: <code>6LU7</code>) gerçek zamanlı 3B Cartoon/Ribbon render görünümü</em>
</p>

<table>
  <tr>
    <td align="center" width="50%">
      <img src="docs/assets/demo_alphafold_plddt.png" alt="AlphaFold pLDDT Güven Renklendirmesi" width="100%" />
      <br><sub><b>AlphaFold DB Entegrasyonu</b> — Otomatik 4 kademeli <code>pLDDT</code> güven renklendirmesi (<code>P69905</code>)</sub>
    </td>
    <td align="center" width="50%">
      <img src="docs/assets/demo_esp_surface.png" alt="Elektrostatik Potansiyel Yüzeyi" width="100%" />
      <br><sub><b>Elektrostatik Potansiyel (ESP)</b> — Taubin yumuşatmalı moleküler yüzey (<code>1CRN</code>)</sub>
    </td>
  </tr>
  <tr>
    <td align="center" width="50%">
      <img src="docs/assets/demo_3d_cartoon.png" alt="Stüdyo 3B Gölgelendirme" width="100%" />
      <br><sub><b>Stüdyo 3B Gölgelendirme</b> — Gökkuşağı N→C şerit ve organik ligand gösterimi (<code>6LU7</code>)</sub>
    </td>
    <td align="center" width="50%">
      <img src="docs/assets/demo_interaction_2d.svg" alt="2B Ligand Etkileşim Haritası (PoseView)" width="100%" />
      <br><sub><b>2B Ligand Etkileşim Haritası</b> — PoseView tarzı H-bağları ve bağlanma cebi analizi (SVG)</sub>
    </td>
  </tr>
</table>

---

## Öne Çıkan Özellikler

### 1. Çoklu Format Yapı G/Ç ve Yerel Önbellekleme
- **RCSB PDB & EBI AlphaFold DB:** `.pdb`, `.cif` (mmCIF) ve AlphaFold UniProt kayıtlarını (örn. `1CRN`, `6LU7`, `P69905`) yerel disk önbelleği ile asenkron indirir.
- **AlphaFold pLDDT Desteği:** AlphaFold modellerini otomatik algılar; 4 kademeli `pLDDT` güven renklendirmesini ve lejantını etkinleştirir.
- **Yapı Dışa Aktarımı:** Tüm yapıyı veya aktif seçimi `.pdb`, `.cif` (mmCIF) ve `.sdf` (MOL/SDF) formatlarında kaydeder.

### 2. Stüdyo Kalitesinde 3B Moleküler Görselleştirme
- **Gösterim Modları:** Cartoon / Ribbon (ikincil yapı duyarlı protein `CA` ve DNA/RNA `C4'` omurgası), Ball & Stick, Spacefill (VDW), Taubin yumuşatmalı Moleküler Yüzey ve Wireframe.
- **Gölgelendiriciler ve Kamera:** 5 shader şablonu (`Cinematic PBR`, `Glossy / Specular PyMOL`, `Scientific Matte`, `Outline / Toon`, `Flat`), koyu/açık tuval, ortografik/perspektif kamera, yüzey opaklığı, Z-dilimleme düzlemleri ve hızlı PyMOL şablonları.
- **Biyofiziksel Renklendirme:** CPK Element, Gökkuşağı (N → C), Zincir Bazlı, PyMOL Zümrüt, B-Faktörü, AlphaFold `pLDDT`, **cKDTree Elektrostatik Potansiyel (ESP)** ve **Fibonacci Küresi Çözücü Erişilebilirliği (SASA / RSA)**.

### 3. Seçim Motoru, Dizi Şeridi ve 3B Cetvel
- **6 Modlu AST Seçim Motoru:** `Zincir`, `Kalıntı Aralığı` (`10-50, 60`), `Kalıntı Adı`, `Atom Adı`, `Element` veya **PyMOL benzeri uzaysal sorgular** (`within 5.0 of organic`, `backbone`, `sidechain`), `VE`/`VEYA` birleştirme, Bağlanma Cebi tespiti ve **Seçime Odaklan**.
- **Eşzamanlı Dizi-Yapı Gezinti Çubuğu:** İkincil yapı veya fizikokimyasal sınıfa göre renklendirilmiş dizi şeridi; 3B sahne ile çift yönlü senkronize (`İncele`, `Seç` ve `Ölç` tıklama modları).
- **3B Ölçüm Cetveli:** Sahnede atomlara tıklayarak veya indeks girerek **Mesafe** (2 atom), **Bağ Açısı** (3 atom) ve **Dihedral / Torsiyon Açısı** (4 atom) ölçümü.

### 4. Biyofiziksel Analiz, Docking ve Ligand Tasarımı
- **Kovalent Olmayan Etkileşimler ve Raporlar:** Hidrojen bağları, tuz köprüleri, disülfit köprüleri, hidrofobik temaslar ve π-yığınlama analizi; **2B PoseView tarzı Ligand Etkileşim Haritası** (SVG / 300 DPI PNG) ve **HTML, CSV veya PDF** formatlarında biyofiziksel rapor dışa aktarımı.
- **Moleküler Yerleştirme (Docking) Görüntüleyici:** AutoDock Vina `.pdbqt` poz dosyalarını yükler, afinite ($\Delta G$, kcal/mol) ve RMSD tablolarını sunar, cep temasları ile H-bağlarını görselleştirir.
- **SMILES'tan 3B Ligand Üretici:** SMILES dizgelerinden veya hazır şablonlardan (Aspirin, Kafein, İbuprofen vb.) geometri optimizasyonlu 3B ligandlar üretip sahneye yerleştirir.

### 5. Yörüngeler, NMR Toplulukları ve Konformasyonel Geçiş (Morphing)
- **Yörünge ve NMR Oynatıcısı:** 256 MB LRU VTK önbelleği ile akıcı oynatma, FPS/döngü kontrolleri ve **GIF / MP4 animasyon dışa aktarımı**.
- **Yörünge Analiz Paneli:** **Kare RMSD**, **Jirasyon Yarıçapı ($R_g$)**, **Atom Bazlı RMSF** ve **İkili (Pairwise) RMSD Isı Haritası** grafikleri + CSV dışa aktarımı.
- **Konformasyonel Geçiş Sihirbazı:** Kabsch ön-hizalamalı, sinüzoidal/doğrusal hızlı ve bağ/çarpışma rahatlatmalı Apo → Holo geçişleri üretir, 3B oynatır ve çok modelli PDB olarak kaydeder.

### 6. Yapısal Hizalama, Dizi Hizalama ve NCBI BLAST
- **3B Yapısal Hizalama:** İteratif aykırı değer budamalı Kabsch SVD çakıştırması, RMSD ve TM-Score hesaplaması, otomatik en iyi zincir eşleştirme, hizalanmış PDB ve kalıntı mesafe tablosu (`.tsv`) çıktısı.
- **İkili ve Çoklu Dizi Hizalama:** BLOSUM62 / DNA destekli, Gotoh afin boşluk cezalı Needleman-Wunsch (küresel) ve Smith-Waterman (yerel) hizalama; UPGMA kılavuz ağaçlı progresif profil-profil MSA (`.aln` ve `.fasta` dışa aktarımı).
- **NCBI BLAST İstemcisi:** İptal destekli asenkron BLAST sorgusu, TSV dışa aktarımı ve tek tıkla **Hit'i 3B Görüntüleyicide Aç** özelliği.

### 7. Yayın ve 3B Baskı Çıktıları
- 3B yazıcılar ve Blender/CAD akışları için manifold/su geçirmezlik kontrollü **STL**, **OBJ** ve **PLY** dışa aktarımı.
- Yüksek çözünürlüklü **PNG** ve vektörel **SVG** render kaydı.

### 8. Çoklu Dil Desteği (i18n)
- Ana ekrandan ve tüm pencerelerdeki `Dil / Language` menüsünden çalışma anında anında **İngilizce (`en`)** ve **Türkçe (`tr`)** geçişi.
- Otomatik anahtar/yer tutucu eşitliği testleriyle (`tests/test_i18n.py`) doğrulanan merkezi [`yoda_ui/i18n.py`](yoda_ui/i18n.py) sözlük yapısı sayesinde yeni diller kolayca eklenebilir.

---

## Hızlı Başlangıç

### Seçenek A: Hazır Paketleri İndirin (Windows / macOS / Linux)
1. [Sürümler (Releases)](https://github.com/keremuysal/yoda-studio/releases/latest) sayfasına gidin.
2. İşletim sisteminize uygun arşivi indirin:
   - **Windows (x64):** `YodaStudio-v3.1.0-win64.zip` → klasöre çıkarıp `YodaStudio.exe` dosyasını çalıştırın.
   - **macOS (Apple Silicon):** `YodaStudio-v3.1.0-macos-arm64.zip` → açıp `YodaStudio.app` uygulamasını başlatın.
   - **Linux (x64):** `YodaStudio-v3.1.0-linux-x64.tar.gz` → çıkarın (`tar -xzf YodaStudio-v3.1.0-linux-x64.tar.gz`) ve `./YodaStudio/YodaStudio` dosyasını çalıştırın.

### Seçenek B: PyPI (`pip`) ile Tek Komutta Kurulum — Windows / macOS / Linux
**Python 3.10+** gerektirir.

```bash
# Tam masaüstü arayüzüyle kurulum (PySide6 + PyVista):
pip install "yoda-studio[gui]"
yoda-studio
```

### Seçenek C: Kaynak Koddan Kurulum ve Çalıştırma
**Python 3.10+** gerektirir.

```bash
git clone https://github.com/keremuysal/yoda-studio.git
cd yoda-studio

python -m venv .venv
# Windows:
.venv\Scripts\activate
# macOS / Linux:
source .venv/bin/activate

pip install -e ".[gui]"
# Alternatif olarak:
# pip install -r requirements.txt

python app.py
```

### Arayüzsüz / Sadece Çekirdek Kütüphane Kullanımı (`yoda_core`)
`yoda_core` Qt'den tamamen bağımsızdır ve VTK/PyVista yüklemelerini PEP 562 ile tembel (lazy) olarak izole eder:

```bash
# PyPI üzerinden arayüzsüz bilimsel çekirdek kurulumu:
pip install yoda-studio

# Veya resmi GitHub Packages (GHCR) container imajını çekin:
docker pull ghcr.io/keremuysal/yoda-studio:3.1.0
docker run --rm ghcr.io/keremuysal/yoda-studio:3.1.0
```

```python
from yoda_core import fetch_structure, parse_structure_text, analyze_structure

result = fetch_structure("1CRN")
atoms = parse_structure_text(result.text, filename_hint=result.filename)[0]
report = analyze_structure(atoms)
print(f"{result.label} yapısından {len(atoms)} atom yüklendi")
```

---

## Geliştirme ve Paketleme

Test paketini çalıştırmak için:

```bash
pip install -e ".[gui,dev]"
pytest -v
```

PyInstaller ile bağımsız Windows paketi oluşturmak için:

```bash
pip install pyinstaller
pyinstaller --clean -y yoda_studio.spec
```

Derlenen dağıtım klasörü `dist/YodaStudio/` altında oluşur.

---

## Katkıda Bulunma ve Belgeler

- **Katkı Rehberi:** Geliştirme kurulumu, kodlama standartları ve yeni dil (i18n) ekleme adımları için [`CONTRIBUTING.md`](CONTRIBUTING.md) dosyasına bakın.
- **Sürüm Notları:** [`CHANGELOG.md`](CHANGELOG.md)
- **Davranış Kuralları:** [`CODE_OF_CONDUCT.md`](CODE_OF_CONDUCT.md)
- **Yol Haritası ve Mimari Rapor:** [`ROADMAP.md`](ROADMAP.md) ve [`ANALYSIS_REPORT.md`](ANALYSIS_REPORT.md)

---

## Lisans

[MIT Lisansı](LICENSE) altında yayınlanmıştır. Telif Hakkı © 2026 A. Kerem Uysal (Kuybiigst-M).
