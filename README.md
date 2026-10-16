# Yoda Studio v3.1 — Biyomoleküler Görselleştirme, Analiz ve Hizalama Platformu

**Yoda Studio**; protein ve nükleik asit (DNA/RNA) yapılarını 3B görselleştiren, ikili ve çoklu dizi hizalaması yapan, iteratif Kabsch algoritmasıyla 3B yapısal çakıştırma (RMSD & TM-Score) hesaplayan ve NCBI BLAST sorguları gerçekleştiren PySide6 & PyVista tabanlı bilimsel masaüstü yazılımıdır.

Detaylı teknik analiz, kök neden incelemeleri ve mimari dokümantasyon için [`ANALYSIS_REPORT.md`](file:///c:/Users/akere/Downloads/Yazilim_ve_Kod_Projeleri/Yoda%20Studio/ANALYSIS_REPORT.md) dosyasına bakabilirsiniz.

## Öne Çıkan Özellikler

- **Çoklu Format ve Disk Önbellekli Veri İndirme (`yoda_core.pdb_io`):** RCSB PDB (`.pdb` ve `.cif` / mmCIF) ile EBI AlphaFold DB (UniProt ID, örn. `P69905`) yapılarını `%LOCALAPPDATA%\YodaStudio\cache` dizininde önbelleğe alarak asenkron indirir. AlphaFold modellerinde otomatik olarak 4 kademeli `pLDDT` güven renklendirmesini ve lejantını etkinleştirir.
- **Stüdyo Kalitesinde 3B Görselleştirme (`yoda_core.meshing`):** Protein (`CA`) ve DNA/RNA (`C4'`) omurgalarını zincir ve ikincil yapı (`HELIX`/`SHEET`) bazında çizen Cartoon/Ribbon, Ball & Stick, Spacefill (VDW), Taubin yumuşatmalı Moleküler Yüzey ve Wireframe modları; 5 farklı gölgelendirici (`Cinematic PBR`, `PyMOL Specular`, `Scientific Matte`, `Outline / Toon`, `Flat`) ve çok modelli NMR yapıları için model gezgini.
- **6 Modlu AST Seçim Motoru ve Kamera Odaklama (`yoda_core.selection`):** `Chain`, `Residue Range (10-50, 60, -3)`, `Residue Name (Resn)`, `Atom Name (O5', C3')`, `Element` ve `Custom / Spatial PyMOL Query` (`within 5.0 of organic`, `backbone`, `sidechain`) sorguları + **`🔍 Zoom to Selection`** kamera odaklama.
- **Yapısal Hizalama ve Dışa Aktarım (`yoda_core.structure_align`):** İteratif aykırı değer budamalı (outlier-pruned) Kabsch SVD süperpozisyonu, TM-score hesaplaması, hedef/hareketli zincir seçimi, hizalanmış PDB (`.pdb`) ve kalıntı mesafe tablosu (`.tsv`) dışa aktarımı.
- **İkili ve Çoklu Dizi Hizalama (`yoda_core.alignment`):** BLOSUM62 ikame matrisi ve ayarlanabilir Gotoh afin boşluk cezalı (`Gap Open` / `Gap Extend`) Needleman-Wunsch / Smith-Waterman ikili hizalama (EMBOSS blok çıktısı); UPGMA kılavuz ağaçlı progresif profil-profil MSA (Clustal `* : .` korunum görünümü ve `.aln` / `.fasta` dışa aktarımı).
- **Güvenli NCBI BLAST İstemcisi:** İptal butonlu (`Cancel Search`) ve NCBI kurallarına uyumlu arka plan sorgu işleyicisi.
- **3B Baskı ve Yayın Çıktıları:** Manifold / su geçirmezlik kontrollü `STL`, `OBJ`, `PLY` mesh dışa aktarımı ve yüksek çözünürlüklü `PNG` / vektörel `SVG` render kaydı.

## Kurulum ve Çalıştırma

1. Sanal ortam oluşturun ve etkinleştirin:
   ```bash
   python -m venv .venv
   .venv\Scripts\activate
   ```

2. Bağımlılıkları yükleyin:
   ```bash
   pip install -r requirements.txt
   ```

3. Birim ve GUI entegrasyon testlerini çalıştırın (155 test):
   ```bash
   pytest -v
   ```

4. Uygulamayı başlatın:
   ```bash
   python app.py
   ```

5. Windows Bağımsız Çalıştırılabilir (`.exe`) Paketini Derleme:
   ```bash
   pip install pyinstaller
   pyinstaller --clean -y yoda_studio.spec
   ```
   Çıktı `dist/YodaStudio/` klasöründe yer alır.
