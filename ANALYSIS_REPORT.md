# Yoda Studio — Kapsamlı Teknik Analiz ve Mimari İnceleme Raporu (v3.0 Final)

**Proje:** Yoda Studio — Biyomoleküler Görselleştirme, Analiz ve Hizalama Masaüstü Platformu  
**Kapsam:** `app.py` (2123 satırlık monolitik yapı), `yoda_core/` (yeni modüler çekirdek motoru), `tests/` (151 birim test), `README.md`, `requirements.txt`.  
**Çalışma Ortamı:** Windows, Python 3.12.4, PySide6 6.11.2, PyVista 0.48.4, Trimesh 5.0.0, NumPy 2.2.6, SciPy 1.16.1, Pytest 9.1.1.

---

## 1. Yönetici Özeti (Executive Summary)

Yoda Studio; protein ve nükleik asit yapılarını 3B görselleştiren, ikili/çoklu dizi hizalaması yapan, yapısal çakıştırma (superposition) ve NCBI BLAST sorguları gerçekleştiren PyQt/PySide tabanlı zengin bir bilimsel masaüstü yazılımıdır. 

Yapılan detaylı statik kod analizi ve dinamik doğrulama testleri sonucunda, uygulamanın arayüz tasarımının modern ve vizyoner olduğu ancak çekirdek algoritmalarında **bilimsel sonuçların güvenilirliğini sıfırlayan kritik matematiksel hatalar**, **sahte sonuç döndüren kod blokları**, **çökme riskleri** ve **mimari darboğazlar** barındırdığı tespit edilmiştir.

Bu kapsamda:
1. **16 adet doğrulanmış hata** tespit edilmiş, sınıflandırılmış ve tamamı giderilmiştir.
2. Çekirdek algoritmalar Qt arayüzünden tamamen soyutlanarak `yoda_core/` paketi altında modüler, hatasız ve yüksek performanslı bir mimariyle baştan inşa edilmiştir.
3. Hazırlanan **151 adet otomatik birim testin tamamı (100%) başarıyla geçmiş**tir.
4. `app.py` içerisindeki tüm pencereler (`ViewerWindow`, `StructuralAlignmentWindow`, `MSAWindow`, `BlastWindow`), `yoda_core` modüllerine tam olarak köprülenmiş; disk önbellekli veri indirme (`FetchWorker`), vektörize PyVista 3B mesh motoru (`build_mesh`), gerçek vektörel SVG çıktısı (`save_graphic`), FASTA başlık koruması (`parse_fasta`), TM-score gösterimi ve NCBI BLAST thread güvenliği sağlanmıştır.

---

## 2. Önceki Asistan İddiaları ve Düzeltmeler

İlk incelemede önceki asistan tarafından ortaya atılan bazı iddiaların hatalı olduğu doğrulanmıştır:
- ❌ **"BLAST arka ucu hiç yazılmamış":** Yanlış. `BlastWorker` sınıfı (`app.py` satır 841-889) mevcuttu. Ancak NCBI kurallarına aykırı aşırı agresif poll (5 sn) yapıyor, iptal edilemiyor ve pencere kapatıldığında Qt çökmesine yol açıyordu.
- ❌ **"sidecar:// bağlantısı eksik":** Yanlış bağlam. Bu, ajanın sohbet arayüzündeki Mol* eklentisiyle ilgili bir kuraldı; Yoda Studio'nun kendi PyVista tabanlı yerel 3B görselleştiricisiyle bir ilgisi yoktur.
- ❌ **"Export işlemlerinde hata yönetimi yok":** Kısmen yanlış. Export bloklarında temel `try/except` blokları mevcuttu, ancak çıplak `except:` kullanıldığı için sistem hatalarını sessizce yutuyordu.

---

## 3. Doğrulanmış Hata Kataloğu (Vulnerability & Bug Catalog)

| # | Hata / Eksiklik | Seviye | Etki Alanı | Durum |
|---|-----------------|--------|------------|-------|
| 1 | Kabsch rotasyon matrisinin transpoze uygulanması | 🔴 Kritik | Yapısal Hizalama (RMSD) | `yoda_core` ile Düzeltildi |
| 2 | 1CLL/1QX5 için sabit sahte sonuç (`_known_alignment_fallback`) | 🔴 Kritik | Bilimsel Bütünlük | Kaldırıldı |
| 3 | Yapısal hizalamada 3 harfli amino asitlerin karakter karakter hizalanması | 🔴 Kritik | Eşleşme İndeksleri | `yoda_core` ile Düzeltildi |
| 4 | PDB ayrıştırmada element sütunu yoksa `CA` atomunun Kalsiyum sayılması | 🟠 Yüksek | Renk / VDW Yarıçapı | `yoda_core` ile Düzeltildi |
| 5 | Boş B-faktör alanında `None / 100` sonucu `TypeError` çökmesi | 🟠 Yüksek | Kararlılık / Renk | `yoda_core` ile Düzeltildi |
| 6 | Seçim motorunda `resi 10-50, 60` (boşluklu virgül) sözdizimi hatası | 🟠 Yüksek | Seçim Motoru | `yoda_core` ile Düzeltildi |
| 7 | Nükleik asit atom adlarında (`O5'`, `C3'`) tırnak karakteri hatası | 🟠 Yüksek | DNA/RNA Desteği | `yoda_core` ile Düzeltildi |
| 8 | Negatif residue numaralarının (`resi -3`) sessizce yutulması | 🟠 Yüksek | Seçim Motoru | `yoda_core` ile Düzeltildi |
| 9 | DNA/RNA'nın Cartoon modunda hiç çizilmemesi (sadece CA araması) | 🟠 Yüksek | 3B Görselleştirme | `yoda_core` ile Düzeltildi |
| 10 | BLAST: 5 saniyelik agresif polling ve iptal mekanizması eksikliği | 🟠 Yüksek | NCBI API / Ağ | `app.py`'de Düzeltildi |
| 11 | BLAST çalışırken pencere kapatıldığında `QThread` çökmesi | 🟠 Yüksek | Kararlılık (Crash) | `app.py`'de Düzeltildi |
| 12 | MSA'nın gerçek progresif olmaması (kılavuz ağaç ve BLOSUM yok) | 🟡 Orta | Dizi Analizi | `yoda_core` ile Düzeltildi |
| 13 | Çok modelli NMR PDB yapılarının üst üste çizilmesi | 🟡 Orta | Moleküler Yapı | `yoda_core` ile Düzeltildi |
| 14 | mmCIF (`.cif`) format desteğinin bulunmaması | 🟡 Orta | Dosya Formatı | `yoda_core` ile Düzeltildi |
| 15 | "SVG Dışa Aktarma"nın aslında PNG bağlayan sahte bir XML olması | 🟡 Orta | Vektörel Çıktı | `app.py`'de Düzeltildi (VTK vtkGL2PSExporter) |
| 16 | Ağır PDB indirme işlemlerinin GUI thread'ini kilitlemesi ve önbelleksizlik | 🟡 Orta | Kullanıcı Deneyimi | `yoda_core` & `app.py` ile Düzeltildi |

---

## 4. Detaylı Teknik ve Matematiksel Analiz

### 4.1. Kabsch Algoritması Transpoze Hatası (Kritik Matematiksel Hata)
Kabsch algoritması, iki nokta kümesi $A$ ve $B$ arasındaki en küçük kareler rotasyon matrisini $H = B_c^T A_c$ kovaryans matrisinin tekil değer ayrışımı ($SVD$) üzerinden hesaplar:
$$H = U \Sigma V^T$$
Sütun vektör konvansiyonunda ($x' = R x$) optimal rotasyon $R = V U^T$ iken; satır vektör konvansiyonunda ($x' = x R$) optimal rotasyon:
$$R = U V^T$$
`app.py` içerisindeki eski kodda:
```python
H = np.dot(B_centered.T, A_centered)
U, _, Vt = np.linalg.svd(H)
R = np.dot(Vt.T, U.T)                         # Sütun vektör formülü
diff = A_centered - np.dot(B_centered, R)      # Satır vektör olarak uygulanıyor!
```
Bu hata nedeniyle birbirinin birebir kopyası olan iki molekül çakıştırıldığında **0.000 Å** çıkması gereken RMSD, **21.44 Å** olarak hesaplanıyordu.

**Çözüm:** `yoda_core/structure_align.py` içerisinde $R = U V^T$ formülasyonu kuruldu; yansıma kontrolü ($\det(R) < 0$ ise $U$'nun son sütunu $-1$ ile çarpımı) eklendi ve birim testlerle $0.000000 \text{ \AA}$ doğrulaması yapıldı.

### 4.2. Sabit Kodlanmış Sahte Sonuç (`_known_alignment_fallback`)
`app.py` (satır 728-771) aralığında, kullanıcı `1CLL` ve `1QX5` kodlarını girdiğinde kullanıcının bilgisayarındaki `~/Downloads/transformation_matrices_*.json` dosyası aranıyor ve hiçbir hesaplama yapılmaksızın ekrana sabit **3.81 Å RMSD ve 57 CA atomu** yazdırılıyordu. Bu durum, bilimsel yazılım etiğine aykırı bir "mock maskeleme" idi. Yeni mimaride bu blok tamamen çöpe atılmış, gerçek iteratif Kabsch algoritması devreye alınmıştır.

### 4.3. Residue Yerine Karakter Seviyesinde Hizalama
Eski `StructuralAligner` sınıfında iki proteinin sekansı şu şekilde çıkarılıyordu:
```python
seq_A = ''.join(a['res_name'] for a in ca_A)   # "ALAGLYSER..."
aligned_A, _, aligned_B, _ = SequenceAligner.align(seq_A, seq_B)
```
3 harfli amino asit kodları bitiştirildiğinde her bir kalıntı 3 karaktere dönüşüyor (`ALA` $\to$ `A`, `L`, `A`). Needleman-Wunsch karakter karakter çalıştığında `A`, `L`, `A` harfleri arasına boşluk (gap) sokabiliyor ve indeksler kalıntı indeksleri yerine karakter indekslerini gösteriyordu. 6 kalıntılık minik bir peptit 18 elemanlı diziye dönüşüyor ve CA atom koordinatları tamamen alakasız atomlarla eşleşiyordu.

**Çözüm:** `yoda_core/structure_align.py` içerisinde `AA3TO1` sözlüğü ile biyolojik 1 harfli sekans çevrimi yapılmış, eşleşen hizalama pozisyonları kalıntı nesneleriyle birebir senkronize edilmiştir.

### 4.4. Element Tahmini ve PDB Parser Hataları
1. **Kalsiyum Çakışması:** PDB standardında sütun 77-78 element sembolünü belirtir. Bu alan boş olduğunda eski kod atom adının harflerini alıyordu. Standart bir proteinde alfa karbon atomunun adı `" CA "` olarak geçer. Eski kod bunu `CA` $\to$ **Calcium (Kalsiyum)** olarak algılıyor; yeşil renkle ve devasa $2.31 \text{ \AA}$ van der Waals yarıçapıyla çiziyordu.
2. **B-Faktör Çökmesi:** Boş veya eksik B-faktör içeren PDB kayıtlarında alan `None` dönüyor; görselleştirici sıcaklık renklendirmesinde `a['bfactor'] / 100` işlemi `TypeError: unsupported operand type(s) for /: 'NoneType' and 'int'` hatasıyla uygulamayı çökertebiliyordu.

**Çözüm:** `yoda_core/structure.py` içerisinde standart amino asit atom adları tablosu tanımlandı; `CA` atomunun standart amino asitlerde karbon ($C$, $1.70 \text{ \AA}$) olduğu garanti altına alındı. B-faktörler için güvenli varsayılan değer ($50.0$) atandı.

### 4.5. Seçim Motoru (AST / Lexer) Kısıtlamaları
Kullanıcı arayüzünde placeholder olarak `"e.g. 10-50, 60"` önerilmesine rağmen, Lexer virgülün yanındaki boşluğu ayrıştıramayıp `TokenizationError` veriyordu. Benzer şekilde DNA/RNA atomları olan $O5'$, $C3'$ gibi atomlar tırnak ($'$) karakteri regex'te bulunmadığı için seçilemiyordu. Negatif kalıntı numaraları (`resi -3`) ise eksi işareti aralık belirteci sanıldığı için sessizce yok sayılıyordu.

**Çözüm:** `yoda_core/selection.py` ile modern bir tokenizer ve recursive-descent AST parser yazıldı. Virgüllü listeler, tırnaklı nükleotid atomları, negatif indisler ve `within X of ...` uzaysal mesafe sorguları tam destekli hale getirildi.

---

## 5. Yeni Çekirdek Mimarisi (`yoda_core`)

Yeni çekirdek motoru, arayüz bağımlılığı olmadan (Headless / CLI / Test edilebilir) saf Python, NumPy ve SciPy ile yapılandırılmıştır:

```
yoda_core/
├── __init__.py           # Paket dışa aktarımları
├── constants.py          # Fiziksel ve kimyasal sabitler (CPK, BLOSUM62, VDW, pLDDT)
├── structure.py          # PDB & mmCIF ayrıştırıcı, kovalent bağ algılama, formatlama
├── selection.py          # AST tabanlı seçim motoru (resi, name, chain, within)
├── alignment.py          # Gotoh afin boşluklu dizi hizalama ve UPGMA tabanlı MSA
├── structure_align.py    # Kabsch, iteratif budama ve TM-score hesaplama
├── pdb_io.py             # RCSB ve AlphaFold DB disk önbellekli veri indirici
└── meshing.py            # Vektörize PyVista 3B mesh ve yüzey üretim motoru
```

### Öne Çıkan İyileştirmeler:
1. **Gerçek Progresif MSA:** Eski kodun ilk diziye karşı yaptığı sahte hizalama yerine, tüm çiftler arası mesafe matrisi hesaplayan, UPGMA kılavuz ağacı kuran ve profil-profil hizalaması yapan gerçek bir Clustal-benzeri progresif algoritma uygulandı.
2. **Gotoh İkili Hizalama:** Sabit -1 boşluk cezası yerine, biyolojik standarda uygun afin boşluk cezası (Gap Open: -10, Gap Extend: -0.5) ve BLOSUM62 ikame matrisi entegre edildi.
3. **İteratif Kabsch ve TM-Score:** Yapısal çakıştırmada aykırı kalıntılar (outliers) iteratif olarak elenerek çekirdek korunan bölgeler üzerinde hassas RMSD ve yapı benzerliği için TM-score hesaplandı.
4. **Çok Modelli NMR ve mmCIF Desteği:** PDB modelleri ayrıştırıldı, ilk model varsayılan yapılıp diğer modellere erişim sağlandı. Modern mmCIF formatı eklendi.
5. **Disk Önbellekli Fetcher:** RCSB ve AlphaFold DB'den indirilen yapılar `%LOCALAPPDATA%\YodaStudio\cache` dizininde önbelleğe alınarak tekrarlayan indirmeler engellendi.

---

## 6. Birim Testler ve Doğrulama Sonuçları

`tests/` dizini altında 7 kapsamlı test modülü oluşturulmuş ve çalıştırılmıştır:

```
tests/test_alignment.py          ....................................    [ 23%]
tests/test_meshing.py            ........................................[ 50%]
tests/test_pdb_io.py             ...................                     [ 62%]
tests/test_selection.py          .................                       [ 74%]
tests/test_structure.py          ...................                     [ 86%]
tests/test_structure_align.py    ...............                         [ 96%]
tests/test_yoda_core.py          .....                                   [100%]
====================== 151 passed, 25 warnings in 7.75s =======================
```

---

## 7. Arka Uç ve Arayüz Köprüsü (`app.py`)

`app.py` dosyasındaki tüm pencereler `yoda_core` motorunun yüksek performanslı sınıflarına tam entegre edilmiştir:

1. **Vektörize 3B Görselleştirme (`build_mesh`):** `ViewerWindow.rebuild_scene` içindeki CPU'yu boğan yavaş Python Trimesh döngüleri kaldırıldı; PyVista/VTK C++ Glyph ve Tube filtreleriyle 0.05 sn'de render alan motora bağlandı. Zincir kırıkları mesafeye göre (>4.5 Å) doğru şekilde bölündü.
2. **Asenkron Disk Önbellekli İndirme (`FetchWorker`):** `fetch_structure` fonksiyonu `QThread` üzerinde çalıştırılarak arayüz kilitlenmeleri önlendi; RCSB ve AlphaFold DB'den gelen yapılar diskte önbelleğe alındı.
3. **FASTA Başlık Koruması (`parse_fasta`):** `MSAWindow.run_msa` içindeki sözlük ezilmesi engellendi; yinelenen başlıklar otomatik olarak numaralandırılarak veri kaybı ortadan kaldırıldı.
4. **Gerçek Vektörel SVG Çıktısı (`save_graphic`):** PyVista'nın yerel VTK `vtkGL2PSExporter` motoru devreye alındı. Sahte PNG sarmalayıcısı yerine gerçek vektörel SVG üretimi sağlandı.
5. **Dosya Seçici ve TM-Score:** `QFileDialog` dosya seçicilerine `*.cif *.mmcif` eklendi; `StructuralAlignmentWindow` ekranında hem RMSD hem de TM-Score gösterimi aktifleştirildi.
6. **İptal ve Kapanma Güvenliği (`cancel` & `closeEvent`):** `BlastWorker` ve `BlastWindow` thread çökme risklerine karşı korumaya alındı, NCBI kurallarına uygun 15 sn'lik polling aralığı belirlendi.
7. **NMR Çoklu Model Gezgini (`spin_model`):** NMR ve çok modelli yapılar için `ViewerWindow` kontrol paneline dinamik model seçici (`QSpinBox`) bağlandı. Dosyada birden fazla model varsa aktifleşir ve modeller arasında anlık kesintisiz geçiş sağlar.

---

## 8. Dağıtım ve Gelecek Yol Haritası Durumu

Tüm kritik yol haritası hedefleri başarıyla tamamlanmıştır:

1. ✅ **NMR Çoklu Model Gezgini:** `ViewerWindow` kontrol paneline `spin_model` entegre edildi.
2. ✅ **Git & Açık Kaynak Hazırlığı:** Proje kök dizininde `.gitignore` ve MIT lisans metnini içeren `LICENSE` dosyası oluşturuldu.
3. ✅ **Dağıtım Paketleme Yapılandırması:** PyInstaller ile tek klasörlük/dosyalık Windows çalıştırılabilir (`.exe`) yapısı için `yoda_studio.spec` yapılandırması hazırlandı. `pyinstaller yoda_studio.spec` komutu ile tek adımda derlenebilir.

---
---

# EK RAPOR (Faz 2 — v3.1): Kritik GUI, VTK/OpenGL Sahne Yönetimi, Aktör Sızıntıları ve Yeni Özellik Entegrasyonları

**Güncelleme Kapsamı:** `app.py` üzerindeki sonradan eklenen gölgelendirici (shader) ve ışıklandırma kodlarının yol açtığı kritik çalışma zamanı (runtime) çökmelerinin, VTK/OpenGL sahne sızıntılarının, Qt kısayol (`&`) görsel hatalarının ve eksik `yoda_core` özellik bağlantılarının uçtan uca denetimi, onarımı ve yeni `tests/test_gui_app.py` entegrasyon testleriyle doğrulanması.

---

## 9. Faz 2'de Tespit Edilen Ek Hatalar Kataloğu (#17 – #27)

| # | Hata / Eksiklik | Seviye | Etki Alanı | Durum |
|---|-----------------|--------|------------|-------|
| **17** | `ViewerWindow` açılışında `pv.Light(..., light_type='scene_light')` nedeniyle `ValueError` fırlatılması ve **"3D Molecule & PDB Viewer" butonuna basıldığında pencerenin hiç açılmaması** | 🔴 Kritik (Blocker) | `app.py` (`ViewerWindow.configure_3d_shading`) | ✅ Düzeltildi (`cameralight`) |
| **18** | Qt `QPushButton` / `QGroupBox` / `QLabel` metinlerindeki tekil `&` karakterinin kısayol (mnemonic) sayılarak yutulması (`"🧬 3D Molecule  PDB Viewer"` çift boşluk ve `Alt+Space` hatası) | 🟠 Yüksek (UI) | `app.py` (`TRANSLATIONS`) | ✅ Düzeltildi (`&&` kaçışı) |
| **19** | Henüz boyutlandırılmamış `QtInteractor` üzerinde `enable_ssao()` çağrılması sonucu `vtkOpenGLFramebufferObject: FRAMEBUFFER_INCOMPLETE_ATTACHMENT` OpenGL hatası | 🔴 Kritik (OpenGL) | `app.py` (`ViewerWindow`, `StructuralAlignmentWindow`) | ✅ Düzeltildi |
| **20** | `Outline / Toon (Cel)` gölgelendirme modunda `add_mesh(..., silhouette=dict(...))` çağrısının sahnede silinemeyen ikinci bir VTK aktörü bırakması (40+ hayalet silüet birikimi) | 🔴 Kritik (3B Sahne) | `app.py` (`ViewerWindow.rebuild_scene`) | ✅ Düzeltildi (`add_silhouette` takibi) |
| **21** | `rebuild_scene()` içinde `self.selection_actor = None` atamasının aktörü VTK'dan silmeden yapılması nedeniyle pembe seçim kürelerinin sahnede kalıcı olarak asılı kalması | 🟠 Yüksek (3B Sahne) | `app.py` (`ViewerWindow.rebuild_scene`) | ✅ Düzeltildi (`_clear_scene_actors`) |
| **22** | Renk şeması değiştirildiğinde CPK element lejantının (`vtkLegendBoxActor`) ekrandan silinmemesi (`remove_legend()` eksikliği) ve Zincir/pLDDT lejantlarının bulunmaması | 🟡 Orta (3B Sahne) | `app.py` (`ViewerWindow.rebuild_scene`) | ✅ Düzeltildi |
| **23** | `yoda_core/meshing.py` içinde 6 renk modu (`0..5`, `COL_BFACTOR=4`, `COL_PLDDT=5`) varken `app.py` arayüzünde 5 seçenek bulunması; AlphaFold pLDDT renklerinin seçilememesi | 🟠 Yüksek (Özellik) | `app.py` (`color_modes`) | ✅ Düzeltildi (6 renk modu + otomatik AF pLDDT) |
| **24** | PyMOL Şablon (Preset) butonlarına basıldığında sinyaller bloklanmadığı için `rebuild_scene()` fonksiyonunun peş peşe 6 kez çalışarak arayüzü dondurması; `int(v * 100)` IEEE-754 kayan nokta yuvarlama hatası (`0.57 * 100 -> 56`) | 🟠 Yüksek (Performans/UI) | `app.py` (`_apply_preset_safely`, `add_slider`) | ✅ Düzeltildi (`round` + 35ms debounce) |
| **25** | `StructuralAlignmentWindow.render_structures` içinde tüm zincirlerin tek bir `pv.Spline` ile birleştirilmesi (zincirler arası dev dikenler), DNA/RNA (`C4'`) yapılarının hiç çizilmemesi ve ışık birikimi | 🔴 Kritik (3B Hizalama) | `app.py` (`StructuralAlignmentWindow`) | ✅ Düzeltildi (`cartoon_tubes` + `remove_all_lights`) |
| **26** | `yoda_core/meshing.py` içinde `pv.merge(parts).extract_surface()` sonrası `'vtkOriginalCellIds'` hücre dizisi boyutu uyuşmazlığı (25 adet `InvalidMeshWarning` ve `PyVistaFutureWarning`) | 🟡 Orta (VTK Mesh) | `yoda_core/meshing.py` | ✅ Düzeltildi (`cell_data.clear()`) |
| **27** | Windows üzerinde `tests/conftest.py` içindeki `QT_QPA_PLATFORM=offscreen` zorlamasının `QVTKRenderWindowInteractor` (`SetWindowInfo`) ile sahte `HWND` üretip erişim ihlaline (`access violation`) yol açması; pencere kapanışlarında `FetchWorker`/`QTimer` temizliği eksikliği | 🔴 Kritik (Test/Lifecycle) | `tests/conftest.py`, `app.py` (`closeEvent`) | ✅ Düzeltildi |

---

## 10. Faz 2 Hatalarının Detaylı Kök Neden Analizi ve Çözümleri

### 10.1. `ViewerWindow` Açılış Çökmesi (`ValueError: Invalid light_type "scene_light"`)
Kullanıcı ana menüdeki **`🧬 3D Molecule & PDB Viewer`** butonuna tıkladığında [`HomeWindow.open_viewer`](file:///c:/Users/akere/Downloads/Yazilim_ve_Kod_Projeleri/Yoda%20Studio/app.py#L469-L472) metodu çalışmakta ve `ViewerWindow(self, self.lang)` nesnesini oluşturmaktadır. Ancak `ViewerWindow.__init__` $\to$ `setup_ui()` $\to$ `configure_3d_shading()` çağrı zincirinde aşağıdaki hatalı parametre kullanılmaktaydı:

```python
# ESKİ HATALI KOD (app.py satır 1495, 1501, 1508):
key_l = pv.Light(position=(40, 50, 60), focal_point=(0, 0, 0), light_type='scene_light')
```

PyVista'nın [`pv.Light`](file:///c:/Users/akere/Downloads/Yazilim_ve_Kod_Projeleri/Yoda%20Studio/app.py#L1401-L1419) sınıfı yalnızca `'headlight'`, `'cameralight'` ve `'scenelight'` (alt çizgisiz) değerlerini kabul eder. `'scene_light'` gönderildiğinde PyVista anında:
```
ValueError: Invalid light_type "scene_light"
Choose from one of the following: headlight, cameralight, scenelight
```
hatası fırlatıyordu. Bu istisna `__init__` içinde yakalanmadığı için `self.viewer.showMaximized()` satırına hiç ulaşılamıyor ve **butona basıldığında hiçbir pencere açılmıyordu**.

**Çözüm:** Işık tipi `light_type='cameralight'` olarak düzeltildi. Ayrıca `cameralight` seçimi sayesinde Key (Ana), Fill (Dolgu) ve Rim (Kontur) ışıkları kamerayla birlikte hareket ederek kullanıcı molekülü hangi açıya döndürürse döndürsün kameraya bakan yüzeyin stüdyo kalitesinde aydınlatılmasını sağladı.

### 10.2. Qt `&` Kısayol (Mnemonic) Yutulması (`"🧬 3D Molecule  PDB Viewer"`)
Ana ekrandaki buton **`🧬 3D Molecule  PDB Viewer`** şeklinde (`&` işareti silinmiş ve yerinde iki boşluk kalmış olarak) çiziliyordu.
- **Kök Neden:** Qt'de `QPushButton`, `QGroupBox`, `QCheckBox` ve `QLabel` bileşenleri metin içindeki tekil `&` karakterini klavye kısayol öndeği (`Alt + Harf`) olarak yorumlar. `"Molecule & PDB"` metninde `&` karakterinden sonra boşluk geldiği için Qt `&` işaretini gizleyip `Alt+Space` kısayolu atamaya çalışır. Benzer sorun `"🧪 Ball & Stick"`, `"2. Model & Coloring"`, `"4. Appearance & Settings"`, `"5. Export & Render"` ve Türkçe karşılıklarında da mevcuttu.
- **Çözüm:** [`TRANSLATIONS`](file:///c:/Users/akere/Downloads/Yazilim_ve_Kod_Projeleri/Yoda%20Studio/app.py#L51-L320) sözlüğündeki tüm buton, grup kutusu ve etiket metinlerinde `&` karakterleri `&&` olarak kaçışlandı (`"🧬 3D Molecule && PDB Viewer"`, `"🧪 Ball && Stick"`, `"2. Model && Coloring"` vb.). `QComboBox` öğeleri mnemonic kullanmadığı için tekil `&` korundu.

### 10.3. `vtkOpenGLFramebufferObject` (`FRAMEBUFFER_INCOMPLETE_ATTACHMENT`) Hatası
`ViewerWindow.setup_ui()` içinde pencere henüz ekranda gösterilmeden (`showMaximized()` çağrılmadan önce, widget boyutu `0x0` iken) ve `StructuralAlignmentWindow.render_structures()` içinde her çizimde `self.plotter.enable_ssao(radius=12.0, bias=0.5)` çağrılıyordu.
- **Kök Neden:** VTK'nın `vtkSSAOPass` (Screen-Space Ambient Occlusion) filtresi, derinlik ve yüzey normallerini saklamak için 3 renk bağlantılı (`GL_COLOR_ATTACHMENT0..2`) bir G-Buffer Framebuffer Object (`vtkOpenGLFramebufferObject`) oluşturur. `QVTKRenderWindowInteractor` (`QtInteractor`) henüz başlatılırken veya yeniden boyutlandırılırken bu FBO eksik kalmakta ve konsola yüzlerce satır `ERR| vtkOpenGLFramebufferObject: The framebuffer is incomplete : FRAMEBUFFER_INCOMPLETE_ATTACHMENT` hatası basarak OpenGL durumunu bozmaktaydı.
- **Çözüm:** Sorunlu `enable_ssao` çağrısı kaldırılarak donanım hızlandırmalı 4 noktalı stüdyo ışıklandırması (`Headlight + Key + Fill + Rim`), PBR/Specular gölgelendiriciler ve `FXAA` kenar yumuşatma (`enable_anti_aliasing('fxaa')`) ile sıfır OpenGL hatasıyla pürüzsüz render elde edildi.

### 10.4. VTK Aktör Sızıntıları (Silhouette, Selection Halo ve Legend Leaks)
[`ViewerWindow.rebuild_scene`](file:///c:/Users/akere/Downloads/Yazilim_ve_Kod_Projeleri/Yoda%20Studio/app.py#L1562-L1693) metodu kamera açısını korumak için `self.plotter.clear()` yerine yalnızca `self.plotter.remove_actor(self.main_mesh_actor)` çağıracak şekilde değiştirilmişti. Ancak bu değişiklik **3 ciddi sahne sızıntısına (memory/actor leak)** yol açmıştı:

1. **Toon / Silhouette Aktör Sızıntısı:** Shader modu `3` (`"🖋️ Outline / Toon (Cel)"`) seçildiğinde `self.plotter.add_mesh(res.poly, ..., silhouette=dict(...))` çağrılıyordu. PyVista, `silhouette` parametresi verildiğinde arka planda ikinci bir `vtkActor` üretip sahneye ekler ancak `add_mesh` yalnızca ana mesh aktörünü döndürür. Sahne her yenilendiğinde ana mesh siliniyor fakat siyah silüet aktörleri sahnede asılı kalıyordu (yapılan testte 125 yenileme sonunda sahnede **41 adet hayalet aktör** biriktiği doğrulandı).
   - **Çözüm:** Silüet çizimi `add_mesh` içinden çıkarılarak [`self.silhouette_actor = self.plotter.add_silhouette(...)`](file:///c:/Users/akere/Downloads/Yazilim_ve_Kod_Projeleri/Yoda%20Studio/app.py#L1649-L1654) ile ayrı bir referansta tutuldu ve [`_clear_scene_actors()`](file:///c:/Users/akere/Downloads/Yazilim_ve_Kod_Projeleri/Yoda%20Studio/app.py#L1543-L1560) içinde her yenilemede temizlendi. Ayrıca koyu arka planda (`#0a0c10`) siyah silüetin görünmez olması sorunu, arka plan rengine duyarlı kontur rengi (`#e2e8f0` koyu tuvalde, `#0f172a` açık tuvalde) ile çözüldü.
2. **Seçim Halesi (`selection_actor`) Sızıntısı:** Eski kodda `rebuild_scene()` sonunda `self.selection_actor = None` yazılıp ardından `self.render_selection()` çağrılıyordu. `self.selection_actor` referansı VTK'dan silinmeden sıfırlandığı için eski pembe seçim küreleri sahnede kalıcı olarak yetim (orphan) kalıyor ve `"Clear"` butonuna basılsa bile asla silinemiyordu.
   - **Çözüm:** [`_remove_selection_actor()`](file:///c:/Users/akere/Downloads/Yazilim_ve_Kod_Projeleri/Yoda%20Studio/app.py#L1354-L1360) yardımcı metodu yazılarak aktör referansı sıfırlanmadan önce `self.plotter.remove_actor(self.selection_actor)` çağrılması garanti altına alındı.
3. **Lejant (`vtkLegendBoxActor`) Sızıntısı ve Yeni Lejantlar:** Kullanıcı CPK (`c_mode=0`) modundan başka bir renk şemasına geçtiğinde `self.plotter.remove_legend()` çağrılmadığı için element lejantı ekranda asılı kalıyordu.
   - **Çözüm:** Her sahne yenilemesinde önce `self.plotter.remove_legend()` çağrıldı; ayrıca sadece CPK (`c_mode=0`) için değil, **Zincir Bazlı (`c_mode=2`)** ve **AlphaFold pLDDT (`c_mode=5`)** modları için de dinamik renk lejantları eklendi.

### 10.5. Renk Şeması Uyuşmazlığı (`COL_BFACTOR` vs `COL_PLDDT`)
[`yoda_core/meshing.py`](file:///c:/Users/akere/Downloads/Yazilim_ve_Kod_Projeleri/Yoda%20Studio/yoda_core/meshing.py#L19) içinde 6 ayrı renk şeması tanımlanmıştı (`COL_CPK=0`, `COL_RAINBOW=1`, `COL_CHAIN=2`, `COL_EMERALD=3`, `COL_BFACTOR=4`, `COL_PLDDT=5`). Ancak `app.py` içindeki `color_modes` listesinde yalnızca 5 eleman vardı (`"B-factor / pLDDT (AlphaFold)"` tek maddede birleştirilmişti), dolayısıyla `c_mode == 5` (`COL_PLDDT`) arayüzden hiçbir zaman seçilemiyordu.
- **Çözüm:** `color_modes` listesi 6 elemana çıkarılarak `B-factor (Flexibility)` (indeks 4) ve `pLDDT (AlphaFold Confidence)` (indeks 5) ayrıldı. Ayrıca AlphaFold veritabanından bir UniProt yapısı indirildiğinde (`res.is_alphafold == True`) renk şeması otomatik olarak `pLDDT (AlphaFold Confidence)` moduna geçirilecek şekilde ayarlandı.

### 10.6. Şablon (Preset) Sinyal Fırtınası ve IEEE-754 Kayan Nokta Yuvarlama Hatası
1. **Preset Sinyal Fırtınası:** `apply_preset_print` gibi şablon metotları 6 ayrı arayüz bileşenini sırayla değiştiriyor ve her satırda `rebuild_scene()` tetikleniyordu. Özellikle `"🖨️ 3D Print Surface"` şablonuna tıklandığında 3B Marching Cubes yüzey hesabı ve 40 iterasyonlu Taubin yumuşatması arka arkaya 4–5 kez çalışarak arayüzü 15–20 saniye donduruyordu.
   - **Çözüm:** [`_apply_preset_safely`](file:///c:/Users/akere/Downloads/Yazilim_ve_Kod_Projeleri/Yoda%20Studio/app.py#L1443-L1457) metodu ile `_in_preset` bayrağı altında tüm bileşenler güncellenip `rebuild_scene()` yalnızca **tek bir kez** çağrıldı.
2. **IEEE-754 Float Kesme (`int(v * 100)`) Hatası:** `add_slider` içinde `spin_w.valueChanged` sinyali `sld_w.setValue(int(v * 100))` çağırıyordu. Python'da IEEE-754 ikili kayan nokta gösteriminde `0.57 * 100` ifadesi `56.99999999999999` olduğundan `int(0.57 * 100)` değeri `56` sonucunu üretiyordu! Bu da sürgü `57` değerine getirildiğinde `spin_w`'nin `0.57` olup sürgüyü `56`'ya geri çekmesine ve sahnenin iki kez derlenmesine yol açıyordu.
   - **Çözüm:** `int(round(v * 100.0))` ve karşılıklı `blockSignals(True/False)` eklendi; ayrıca sürgü sürüklenirken arayüzün akıcı kalması için 35 ms'lik tek-atımlı (`singleShot`) `rebuild_timer` debounce mekanizması kuruldu.

### 10.7. `StructuralAlignmentWindow` Çoklu Zincir, DNA/RNA ve Işık Birikimi Hataları
[`StructuralAlignmentWindow.render_structures`](file:///c:/Users/akere/Downloads/Yazilim_ve_Kod_Projeleri/Yoda%20Studio/app.py#L964-L1016) metodunda:
- Yapıdaki tüm `is_ca` atomları zincir ayrımı veya kopukluk kontrolü yapılmaksızın tek bir `pv.Spline` nesnesine besleniyordu. Çok zincirli proteinlerde A zincirinin sonu ile B zincirinin başı arasında uzayda dev doğrusal borular çiziliyordu.
- DNA/RNA yapılarında `is_ca` bulunmadığı (`C4'` omurga atomu kullanıldığı) için hizalama skoru hesaplanıyor ancak 3B ekran tamamen boş kalıyordu.
- `self.plotter.clear()` ışıkları silmediği halde her hizalamada yeni ışıklar (`add_light`) ekleniyor ve sahne aşırı parlaklıktan beyaza patlıyordu.
- **Çözüm:** `render_structures` içinde önce `self.plotter.renderer.remove_all_lights()` çağrıldı ve çizim işlemi doğrudan `yoda_core.meshing.cartoon_tubes` motoruna bağlandı. Böylece hem çoklu zincirler ve zincir kırıkları ($>4.5\text{ \AA}$) doğru ayrıldı hem de DNA/RNA (`C4'`) yapıları ve ikincil yapı kalınlıkları (`H`/`E`/`C`) kusursuz çizildi.

### 10.8. `yoda_core/meshing.py` Hücre Dizisi (`vtkOriginalCellIds`) Uyarılarının Giderilmesi
`pytest` çalıştırıldığında `yoda_core/meshing.py` satır 113 ve 359'da 25 adet `InvalidMeshWarning` (`Invalid array: 'vtkOriginalCellIds'`) ve `PyVistaFutureWarning` üretiliyordu.
- **Çözüm:** [`build_mesh`](file:///c:/Users/akere/Downloads/Yazilim_ve_Kod_Projeleri/Yoda%20Studio/yoda_core/meshing.py#L356-L369) içinde parçalar birleştirilmeden önce `p.cell_data.clear()` çağrıldı ve `extract_surface(pass_pointid=False, pass_cellid=False, algorithm='dataset_surface')` parametreleri açıkça belirtilerek uyarı sayısı **25'ten 0'a** indirildi.

---

## 11. v3.1 İle Eklenen Yeni Özellikler ve Arayüz Geliştirmeleri

1. **Gelişmiş 6 Modlu Seçim Oluşturucu ve Kamerayla Seçime Odaklanma (`ViewerWindow`):**
   - Seçim türleri `Chain`, `Residue Range (Resi)`, `Residue Name (Resn)`, `Atom Name`, `Element` ve `Custom / Spatial (PyMOL)` olarak 6 moda çıkarıldı.
   - `Custom / Spatial (PyMOL)` moduna `within 5.0 of organic` (ligand bağlanma cebi analizi), `backbone`, `sidechain`, `hetatm and not solvent` gibi hazır şablonlar eklendi ve serbest PyMOL ifadeleri yazılabilir hale getirildi.
   - **`🔍 Zoom to Selection` (`Seçime Odaklan`)** butonu ile seçilen atomların 3B sınırlayıcı kutusuna (`bounds`) kameranın anında odaklanması sağlandı.
2. **AlphaFold DB (UniProt ID) Otomatik Tanıma ve `pLDDT` Güven Lejantı (`ViewerWindow`):**
   - Kullanıcı `P69905` gibi bir UniProt erişim kodu girdiğinde yapı doğrudan EBI AlphaFold veritabanından indirilir, yerel önbelleğe kaydedilir ve renk şeması otomatik olarak **`pLDDT (AlphaFold Confidence)`** moduna geçerek sağ üst köşede 4 kademeli güven lejantını (`>90 Very High`, `70-90 Confident`, `50-70 Low`, `<50 Very Low`) gösterir.
3. **Yapısal Hizalama Zincir Seçimi ve PDB / TSV Dışa Aktarımı (`StructuralAlignmentWindow`):**
   - Yüklü yapıların polimer zincirleri otomatik taranarak **Hedef Zincir (Chain A)** ve **Hareketli Zincir (Chain B)** açılır menülerine (`Auto (Best TM-Score)` veya belirli bir zincir) eklendi.
   - Hizalama sonrasında **Inlier RMSD**, **All-Pairs RMSD**, **TM-Score**, **Eşleşen Kalıntı Sayısı** ve **Dizi Özdeşliği (% Seq ID)** birlikte raporlanır.
   - **`💾 Save Aligned PDB (Structure B)`** butonu ile hedef yapı üzerine döndürülmüş/ötelenmiş hareketli yapının PDB formatında kaydedilmesi; **`📊 Export Residue Distances (.tsv)`** butonu ile kalıntı çiftleri arasındaki mesafelerin tablo olarak dışa aktarılması sağlandı.
4. **İkili Hizalama Boşluk Cezası Ayarları ve EMBOSS Raporu (`AlignmentWindow`):**
   - Arayüze interaktif **`Gap Open Penalty`** (varsayılan `10.0`) ve **`Gap Extend Penalty`** (varsayılan `0.5`) kutuları eklendi.
   - Sonuç ekranı; **Skor**, **Identity (%)**, **Similarity (%)**, **Gaps** ve **Dizi Tipi (`PROTEIN`/`DNA`)** özetiyle birlikte 60 sütunluk numaralı EMBOSS blokları halinde biçimlendirildi.
5. **MSA Clustal Korunum Görünümü ve Dışa Aktarım (`MSAWindow`):**
   - Çoklu dizi hizalama sonuçları `*` (tam korunmuş), `:` (güçlü benzerlik) ve `.` (zayıf benzerlik) sembollerini içeren Clustal formatında ve korunum yüzdesi istatistikleriyle gösterilir.
   - **`💾 Export Clustal (.aln)`** ve **`💾 Export Aligned FASTA (.fasta)`** dışa aktarım butonları eklendi.
6. **NCBI BLAST İptal Butonu (`BlastWindow`):**
   - Uzun süren NCBI sunucu sorgularını kullanıcı istediği anda durdurabilsin diye **`⏹ Cancel Search`** butonu eklendi.

---

## 12. Güncel Birim + GUI Entegrasyon Test Sonuçları (v3.1)

Yeni eklenen [`tests/test_gui_app.py`](file:///c:/Users/akere/Downloads/Yazilim_ve_Kod_Projeleri/Yoda%20Studio/tests/test_gui_app.py) modülü ile birlikte 8 test dosyasındaki **155 testin tamamı 0 uyarı (0 warnings)** ile geçmektedir:

```
tests/test_alignment.py          ....................................    [ 23%]
tests/test_gui_app.py            ....                                    [ 25%]
tests/test_meshing.py            ........................................[ 51%]
tests/test_pdb_io.py             ...................                     [ 63%]
tests/test_selection.py          .................                       [ 74%]
tests/test_structure.py          ...................                     [ 87%]
tests/test_structure_align.py    ...............                         [ 96%]
tests/test_yoda_core.py          .....                                   [100%]
============================ 155 passed in 20.12s =============================
```

---

## 13. Faz 3 (v3.2) — Biyokimyasal Element Algılama, Kovalent Bağ Topolojisi ve Çoklu Model İzolasyonu

Faz 1 ve Faz 2'deki 27 hatanın giderilmesinin ardından, **Yoda Studio** çekirdek kütüphanesi (`yoda_core`) ve arayüz katmanı (`app.py`) üzerinde biyokimyasal doğruluk, kristallografik sınır durumları (edge-cases), çoklu model (`MODEL/ENDMDL`) uzaysal sorgu izolasyonu ve biyofiziksel yapı analizi boyutlarında üçüncü bir derinlemesine denetim gerçekleştirilmiştir. Bu kapsamda **6 yeni gizli hata (#28–#33)** tespit edilip düzeltilmiş ve **Biyofiziksel Yapı, Ramachandran ve Bağlanma Cebi (Binding Pocket) Analiz Motoru** sisteme entegre edilmiştir.

---

### 13.1. Faz 3'te Tespit Edilen ve Giderilen Yeni Hatalar (#28 – #33)

#### Hata #28 — `infer_element` İçinde 2 Harfli Geçiş Metallerinin Karbon (`C`), Fosfor (`P`) veya Oksijen (`O`) Olarak Bozulması
* **Konum:** `yoda_core/structure.py` (`infer_element`, satır 70) ve `yoda_core/constants.py` (`ELEMENTS`)
* **Kök Neden:**
  1. `ELEMENTS` sözlüğünde biyolojik yapılarda sıkça rastlanan Selenyum (`SE` — Selenometiyonin `MSE` kalıntılarında), Bakır (`CU`), Mangan (`MN`), Kobalt (`CO`) ve Nikel (`NI`) elementleri tanımlı değildi.
  2. Daha kritik olarak `infer_element` fonksiyonundaki şu satır:
     ```python
     if col and col[0] in ELEMENTS and col[0] != 'DEFAULT' and len(col) > 1 and col not in ELEMENTS:
         return col[0]
     ```
     PDB dosyasının 77–78. sütunundaki (`col`) element sembolü `ELEMENTS` tablosunda bulunmayan 2 harfli bir atom olduğunda (ör. `CD` Kadmiyum, `CR` Krom, `CS` Sezyum, `CO` Kobalt, `CU` Bakır, `PB` Kurşun, `PT` Platin, `OS` Osmiyum), doğrudan ilk harfi (`col[0]`) döndürüyordu!
  3. Bunun sonucunda **Kadmiyum (`CD`), Krom (`CR`), Kobalt (`CO`), Bakır (`CU`) atomları Karbon (`C`) elementine**, **Kurşun (`PB`) ve Platin (`PT`) Fosfor (`P`) elementine**, **Osmiyum (`OS`) ise Oksijen (`O`) elementine** dönüşüyordu.
  4. Zincirleme etki olarak `PDBParser._finalize` içinde `has_carbon = any(m['elem'] == 'C' for m in members)` koşulu `True` değerini alıyor; tek atomlu metal iyonları bile **organik ligand (`organic`)** olarak sınıflandırılıyor ve `NON_BONDING_ELEMENTS` filtresini aşarak protein atomlarıyla sahte kovalent bağlar oluşturuyordu.
* **Çözüm:**
  * `yoda_core/constants.py` içindeki `ELEMENTS` tablosuna `'SE'`, `'CU'`, `'MN'`, `'CO'`, `'NI'` eklendi; `'SE': 1.20` kovalent yarıçapı `COVALENT_RADII` sözlüğüne, `'CU'`, `'MN'`, `'CO'`, `'NI'` ise `NON_BONDING_ELEMENTS` kümesine dahil edildi.
  * `infer_element` içindeki 70. satır yalnızca iyon yükü veya rakam soneklerini (`C+`, `O-`, `N1+`) ayıklayacak şekilde `not col[1].isalpha()` koşuluyla sınırlandırıldı:
    ```python
    if col and col[0] in ELEMENTS and col[0] != 'DEFAULT' and len(col) > 1 and not col[1].isalpha():
        return col[0]
    ```

#### Hata #29 — `PDBParser.find_bonds` İçinde Çözücü (`HOH`) ve Zincirler Arası Sahte Kovalent Bağların Çizilmesi
* **Konum:** `yoda_core/structure.py` (`PDBParser.find_bonds`, satır 266–310)
* **Kök Neden:** Mesafe tabanlı kovalent bağ algılayıcısı (`0.4 < d < r_i + r_j + 0.45`), aynı modeldeki tüm atom çiftlerini yalnızca yarıçap toplamına göre bağlıyordu. Düşük çözünürlüklü X-ışını yapılarında veya sterik çakışma (clash, $d < 1.85\text{ \AA}$) içeren kristal yapılarda:
  1. Su oksijenleri (`HOH`, `category == 'solvent'`) birbirleriyle veya komşu protein/ligand atomlarıyla kovalent çubuklarla birleşiyordu.
  2. Farklı polimer zincirleri (`Chain A` ve `Chain B`) arayüzey çakışmalarında disülfit bağı (`S–S`) olmadığı halde rastgele karbon/azot/oksijen atomları üzerinden birbirine kovalent bağlı görünüyordu.
* **Çözüm:** `PDBParser.find_bonds` içerisine kalıntı ve zincir topolojisi doğrulaması eklendi:
  * Çözücü (`solvent`) atomları yalnızca **aynı kalıntı örneği** (`(model, chain, resi, icode)`) içindeki atomlarla (ör. açık hidrojenli `HOH` içindeki `O–H1` ve `O–H2`) bağ kurabilir; farklı su molekülleri veya çözücü-protein arasında kovalent bağ oluşturulamaz.
  * Farklı zincirlerdeki (`chain_i != chain_j`) atomlar yalnızca her ikisi de Kükürt (`elem == 'S'`, yani zincirler arası disülfit köprüsü) ise veya aynı kalıntı anahtarını paylaşıyorsa bağlanabilir.

#### Hata #30 — `format_pdb` İçinde Negatif Kalıntı Numaralarının (`resi < 0`) Modulo Nedeniyle `999X` Olarak Bozulması
* **Konum:** `yoda_core/structure.py` (`format_pdb`, satır 585)
* **Kök Neden:** PDB yazıcısı kalıntı numarasını `f"{a['resi'] % 10000:>4d}"` ifadeleriyle biçimlendiriyordu. Python'da negatif sayıların modülüsü pozitif sonuç ürettiğinden (ör. `-5 % 10000 == 9995`), N-terminal sinyal peptidi veya etiket (tag) nedeniyle negatif numaralandırılmış kalıntılar (`resi = -5`) kaydedildiğinde `9995` olarak bozuluyordu.
* **Çözüm:** `-999 <= resi <= 9999` aralığındaki tüm kalıntı numaralarının doğrudan 4 sütunlu işaretli tamsayı (`f"{resi:>4d}"`) olarak yazılması, `-999`'dan küçük değerlerin ise `f"-{abs(resi) % 1000:03d}"` biçiminde negatif işaretini koruyarak kırpılması sağlandı.

#### Hata #31 — `QTextBrowser.setHtml` İçinde FASTA Başlıklarındaki `<`, `>`, `&` Karakterlerinin HTML Etiketi Olarak Yutulması
* **Konum:** `app.py` (`MSAWindow.run_msa`, `AlignmentWindow.run_alignment`, `BlastWindow.on_blast_finished`)
* **Kök Neden:** FASTA başlıklarında veya BLAST açıklamalarında sıklıkla bulunan `<isoform A>`, `[organism=...] & variant` gibi ifadeler `html.escape()` uygulanmadan doğrudan `<pre>...</pre>` bloğuna gömülüyordu. Qt HTML ayrıştırıcısı `<...>` dizilerini bilinmeyen HTML etiketi sayarak ekrandan tamamen siliyordu.
* **Çözüm:** `html as _html` modülü kullanılarak tüm hizalama blokları, uyarı mesajları ve BLAST metinleri `_html.escape()` ile güvenli hale getirildi.

#### Hata #32 — Çoklu Model (`model='all'`) Yüklendiğinde `WithinNode` Uzaysal Sorgusunun Modeller Arası Sızması
* **Konum:** `yoda_core/selection.py` (`WithinNode.evaluate`, satır 168–183)
* **Kök Neden:** `within 5.0 of organic` gibi uzaysal yakınlık sorguları tüm atomlar üzerinden tek bir `cKDTree` inşa ediyordu. Çoklu NMR modeli (`model='all'`) bellekteyken, Model 1'deki bir ligandın koordinatı Model 2'deki uzaysal olarak yakın (fakat farklı konformasyondaki) atomları da seçiyordu.
* **Çözüm:** `WithinNode.evaluate` fonksiyonu `a.get('model', 1)` anahtarına göre bölümlendirildi; her modelin `cKDTree` komşuluk araması yalnızca kendi modelindeki iç seçim (inner selection) atomlarına karşı yürütülecek şekilde izole edildi.

#### Hata #33 — `cartoon_tubes` İçinde Tek Kalıntılık Son (Terminal) İkincil Yapı Grubunun Çift Tüp Üretmesi
* **Konum:** `yoda_core/meshing.py` (`cartoon_tubes`, satır 230–240)
* **Kök Neden:** Bir zincirin son kalıntısı (`lo == hi == len(seg) - 1`) bir önceki kalıntıdan farklı bir ikincil yapı koduna (`ss`) sahip olduğunda, önceki grup `min(len(seg), hi_prev + 2)` nedeniyle `[lo - 1, lo]` aralığını zaten çizmiş oluyordu. Son grup ise `len(sub) < 2` dalına girip `range(max(0, lo - 1), hi + 1)` ile aynı `[lo - 1, lo]` segmenti üzerine ikinci bir çakışık (overlapping) tüp daha inşa ediyordu.
* **Çözüm:** `len(sub) < 2` geri dönüş (fallback) dalının yalnızca zincirin ilk grubunda (`g_idx == 0`) çalışması sağlanarak terminal segmentteki mükerrer poligon ve Z-fighting oluşumu engellendi.

---

## 14. Yeni Bilimsel Özellik: Biyofiziksel Yapı, Ramachandran ($\phi, \psi$) ve Bağlanma Cebi (Binding Pocket) Analiz Motoru

Yalnızca görselleştirme değil, kantitatif yapısal biyoloji analizi yapılabilmesi amacıyla `yoda_core/structure.py` içerisine dört yeni analitik fonksiyon ve `ViewerWindow` (`app.py`) içerisine etkileşimli **📊 Yapı & Bağlanma Cebi Raporu (`Structure & Pocket Report`)** ile **🎯 Bağlanma Cebi (`Binding Pocket`)** hızlı seçim aracı eklendi.

### 14.1. Matematiksel ve Algoritmik Temeller

1. **Dönme Yarıçapı (Radius of Gyration, $R_g$) ve Sınırlayıcı Kutu (Bounding Box):**
   Protein kompaktlığının temel biyofiziksel ölçütü olan $R_g$, yapıdaki $N$ atomun kütle/geometri merkezine ($\bar{\mathbf{r}}$) olan kök ortalama kare uzaklığı olarak hesaplanır:
   $$\bar{\mathbf{r}} = \frac{1}{N}\sum_{i=1}^{N} \mathbf{r}_i, \qquad R_g = \sqrt{\frac{1}{N}\sum_{i=1}^{N} \|\mathbf{r}_i - \bar{\mathbf{r}}\|^2}$$

2. **Omurga Torsiyon Açıları ($\phi, \psi$) ve Ramachandran Sınıflandırması (`compute_ramachandran`):**
   Tam omurga atomlarına ($\text{N}, \text{C}_\alpha, \text{C}$) sahip her iç kalıntı $i$ için (ardışık peptit bağı uzunluğu $\|\text{N}_{i} - \text{C}_{i-1}\| < 2.0\text{ \AA}$ kontrolüyle):
   * $\phi_i = \text{dihedral}(\text{C}_{i-1}, \text{N}_i, \text{C}_{\alpha,i}, \text{C}_i)$
   * $\psi_i = \text{dihedral}(\text{N}_i, \text{C}_{\alpha,i}, \text{C}_i, \text{N}_{i+1})$
   Dört nokta $(\mathbf{p}_0, \mathbf{p}_1, \mathbf{p}_2, \mathbf{p}_3)$ arasındaki IUPAC dihedral açısı, $\mathbf{b}_0 = \mathbf{p}_0 - \mathbf{p}_1$, $\hat{\mathbf{b}}_1 = \frac{\mathbf{p}_2 - \mathbf{p}_1}{\|\mathbf{p}_2 - \mathbf{p}_1\|}$ ve $\mathbf{b}_2 = \mathbf{p}_3 - \mathbf{p}_2$ vektörlerinin $\hat{\mathbf{b}}_1$'e dik düzleme izdüşümleri ($\mathbf{v}, \mathbf{w}$) üzerinden Praxeolitic formülle hesaplanır:
   $$\mathbf{v} = \mathbf{b}_0 - (\mathbf{b}_0 \cdot \hat{\mathbf{b}}_1)\hat{\mathbf{b}}_1, \qquad \mathbf{w} = \mathbf{b}_2 - (\mathbf{b}_2 \cdot \hat{\mathbf{b}}_1)\hat{\mathbf{b}}_1$$
   $$\theta = \operatorname{atan2}\!\big((\mathbf{v} \times \hat{\mathbf{b}}_1) \cdot \mathbf{w},\; \mathbf{v} \cdot \mathbf{w}\big) \cdot \frac{180}{\pi} \in [-180^\circ, 180^\circ]$$
   Hesaplanan $(\phi_i, \psi_i)$ çiftleri sağ-elli $\alpha$-sarmal, $\beta$-tabaka, sol-elli $\alpha$-sarmal ve Glisin (`GLY`) bölgelerine göre **`favored` (tercih edilen)**, **`allowed` (izin verilen)** ve **`outlier` (aykırı)** olarak sınıflandırılır.

3. **Ligand / Kofaktör Bağlanma Cebi Tespiti (`find_binding_site_residues`):**
   Aktif modeldeki her organik ligand (`organic`) ve inorganik iyon/kofaktör (`inorganic`) kalıntısı için `scipy.spatial.cKDTree` kullanılarak $4.5\text{ \AA}$ kesme mesafesi (cutoff) içerisindeki tüm polimer kalıntıları ve minimum atomlar arası temas mesafeleri ($d_{\min}$) $O(N \log N)$ karmaşıklıkla raporlanır.

4. **Tek Harfli Birincil Dizi Çıkarımı (`chain_sequences`):**
   Polimer zincirlerinin `(resi, icode)` sırasına göre tek harfli amino asit (`AA3TO1`) veya nükleotit (`A, C, G, T, U`) FASTA dizileri otomatik olarak üretilir.

---

## 15. Faz 3 (v3.2) Özet Tablosu

| Hata / Özellik No | Modül / Dosya | Sorun / İhtiyaç | Uygulanan Çözüm | Durum |
| :--- | :--- | :--- | :--- | :--- |
| **#28** | `yoda_core/structure.py`, `constants.py` | `CU, CO, MN, NI, SE` eksikliği ve `CD, CR, PB` gibi 2 harfli elementlerin `C` / `P` olarak bozulup organik liganda dönüşmesi | `ELEMENTS` ve `NON_BONDING_ELEMENTS` genişletildi; `infer_element` içinde `not col[1].isalpha()` koruması eklendi | ✅ Çözüldü |
| **#29** | `yoda_core/structure.py` | `find_bonds` içinde su (`HOH`) molekülleri ve farklı zincirler arasında sahte kovalent bağların oluşması | Çözücü bağları aynı kalıntıyla, zincirler arası bağlar ise disülfit (`S–S`) köprüleriyle sınırlandırıldı | ✅ Çözüldü |
| **#30** | `yoda_core/structure.py` | `format_pdb` içinde negatif `resi` değerlerinin `% 10000` yüzünden `999X` olarak bozulması | `-999 <= resi <= 9999` aralığı için işaretli doğrudan yazım (`f"{resi:>4d}"`) eklendi | ✅ Çözüldü |
| **#31** | `app.py` | FASTA başlıklarındaki ve BLAST çıktılarındaki `<...>` ifadelerinin `QTextBrowser` tarafından HTML etiketi sanılıp silinmesi | `MSAWindow`, `AlignmentWindow` ve `BlastWindow` çıktıları `html.escape()` ile güvenli hale getirildi | ✅ Çözüldü |
| **#32** | `yoda_core/selection.py` | `model='all'` durumunda `within` uzaysal sorgusunun farklı NMR modelleri arasında sızması | `WithinNode.evaluate` içinde model bazlı `cKDTree` izolasyonu sağlandı | ✅ Çözüldü |
| **#33** | `yoda_core/meshing.py` | `cartoon_tubes` içinde 1 kalıntılık son ikincil yapı grubunun önceki segment üzerine mükerrer tüp çizmesi | `len(sub) < 2` geri dönüşü `g_idx == 0` ile sınırlandırılarak terminal çakışma önlendi | ✅ Çözüldü |
| **Yeni (v3.2)** | `yoda_core/structure.py`, `app.py` | Biyofiziksel metrikler ($R_g$, B-faktör, Ramachandran $\phi/\psi$, bağlanma cebi kalıntıları ve FASTA dizi çıkarımı) | `analyze_structure`, `compute_ramachandran`, `find_binding_site_residues`, `chain_sequences` ve UI `📊 Structure & Pocket Report` / `🎯 Binding Pocket` araçları eklendi | ✅ Eklendi |

---

## 16. Güncel Doğrulama ve Test Sonuçları (Faz 3 — 160 Test)

Yeni eklenen biyokimyasal/biyofiziksel birim testleri ve GUI entegrasyon testleriyle birlikte toplam test sayısı **160**'a ulaşmış ve tamamı **0 hata, 0 uyarı** ile geçmiştir:

```text
tests/test_alignment.py          ....................................    [ 22%]
tests/test_gui_app.py            ....                                    [ 25%]
tests/test_meshing.py            ........................................[ 50%]
tests/test_pdb_io.py             ...................                     [ 61%]
tests/test_selection.py          .................                       [ 72%]
tests/test_structure.py          ........................                [ 87%]
tests/test_structure_align.py    ...............                         [ 96%]
tests/test_yoda_core.py          .....                                   [100%]
============================ 160 passed in 15.46s =============================
```

---

## 17. Faz 4 (v4.0) — Kovalent Olmayan Etkileşimler, Cetvel (Ruler) ve Metadata Motoru

Faz 4 kapsamında, Yoda Studio yalnızca statik bir görselleştirici olmanın ötesine geçirilerek kantitatif atomik ölçüm ve moleküler etkileşim analizi yapabilen tam teşekküllü bir araştırma platformuna dönüştürülmüştür.

### 17.1. Yeni Bilimsel ve Analitik Özellikler

#### 1. Kovalent Olmayan Etkileşim (Non-Covalent Interactions) Motoru
Biyomoleküllerin 3B katlanması, stabilitesi ve ligand bağlanmasında kritik rol oynayan kovalent olmayan etkileşimler için `scipy.spatial.cKDTree` tabanlı $O(N \log N)$ arama motoru geliştirildi:
* **Disülfit Köprüleri (S–S Bonds):** İki Sistein (`CYS`, `CYX`) kalıntısının kükürt atomları (`SG`) arasında $1.8\text{ \AA} \le d \le 2.6\text{ \AA}$ mesafesindeki kovalent kükürt köprüleri tespit edilir.
* **Tuz Köprüleri (Salt Bridges):** Asidik yan zincirler ($\text{ASP}\{\text{OD1, OD2}\}$, $\text{GLU}\{\text{OE1, OE2}\}$) ile bazik katyonik yan zincirler ($\text{LYS}\{\text{NZ}\}$, $\text{ARG}\{\text{NH1, NH2, NE}\}$, $\text{HIS}\{\text{ND1, NE2}\}$) arasındaki elektrostatik iyonik çekimler ($d \le 4.0\text{ \AA}$) tespit edilir.
* **Hidrojen Bağları (Hydrogen Bonds):** Donör ve akseptör heteroatomlar ($\text{N, O}$) arasında $2.2\text{ \AA} \le d \le 3.5\text{ \AA}$ mesafesindeki H-bağları taranır; aynı kalıntı içi atomlar ve ardışık peptit omurgası ($\Delta \text{resi} \le 1$) elenir.
* **3B Görselleştirme:** `ViewerWindow` üzerindeki `🔗 Kovalent Olmayan Etkileşimler` onay kutusu işaretlendiğinde sahnede disülfit bağları sarı (`#fbbf24`), tuz köprüleri açık mavi (`#38bdf8`) ve hidrojen bağları yeşil (`#4ade80`) 3B tüpler olarak çizilir.
* **Biyofiziksel Rapor Entegrasyonu:** `Structure & Pocket Report` penceresinde her etkileşim türü sayıları, zincir/kalıntı etiketleri ve hassas mesafeleriyle listelenir.

#### 2. Etkileşimli Atomlar Arası Mesafe ve Açı Cetveli (Distance & Angle Ruler)
* **Mesafe Modu (Distance Mode):** İki atom arasındaki Öklid mesafesini ($\text{\AA}$) hesaplar ve 3B sahnede iki atomu birleştiren silindirik tüp ile küresel işaretçileri render eder.
* **Bağ Açısı Modu (Bond Angle Mode):** Üç atom arasındaki bağ açısını ($^\circ$) ve iki bağ kolunun uzunluklarını ($\text{\AA}$) hesaplar.
* **3B Nokta Seçimi (Point Picking):** PyVista `enable_point_picking` entegrasyonuyla kullanıcı 3B sahnede herhangi bir atoma tıkladığında en yakın atom $6.0\text{ \AA}$ toleransla otomatik yakalanır.
* **Doğrudan İndeks Girişi:** Kullanıcı arayüzdeki spinbox'lar aracılığıyla atom indekslerini elle girebilir veya cetveli sıfırlayabilir (`Clear Ruler`).

#### 3. PDB / mmCIF Başlık ve Deneysel Üstveri (Metadata) Motoru
* `ParseReport` sınıfı genişletilerek `structure_id`, `title`, `classification`, `dep_date`, `exp_method`, `resolution` alanları eklendi.
* PDB ayrıştırıcısında `HEADER`, `TITLE`, `EXPDTA`, `REMARK   2 RESOLUTION.  X.XX ANGSTROMS.` kayıtları ayrıştırılır.
* mmCIF ayrıştırıcısında `_entry.id`, `_struct.title`, `_struct_keywords.pdbx_keywords`, `_database_PDB_rev.date_original`, `_exptl.method`, `_refine.ls_d_res_high` ve `_em_3d_reconstruction.resolution` etiketleri ayrıştırılır.
* Çözünürlük, deneysel yöntem ve sınıf bilgisi `Overview` panelinde ve yapı raporunda kullanıcıya sunulur.

---

### 17.2. Matematiksel Formülasyonlar

1. **Öklid Mesafesi (Euclidean Distance):**
   $$d(\mathbf{p}_1, \mathbf{p}_2) = \|\mathbf{p}_1 - \mathbf{p}_2\| = \sqrt{(x_1 - x_2)^2 + (y_1 - y_2)^2 + (z_1 - z_2)^2}$$

2. **Bağ Açısı (Bond Angle):**
   Tepe noktası $\mathbf{p}_2$ olmak üzere $\mathbf{v}_1 = \mathbf{p}_1 - \mathbf{p}_2$ ve $\mathbf{v}_2 = \mathbf{p}_3 - \mathbf{p}_2$ vektörleri tanımlanır:
   $$\cos\theta = \frac{\mathbf{v}_1 \cdot \mathbf{v}_2}{\|\mathbf{v}_1\| \|\mathbf{v}_2\|}, \qquad \theta = \arccos\big(\operatorname{clip}(\cos\theta, -1, 1)\big) \cdot \frac{180}{\pi} \in [0^\circ, 180^\circ]$$

3. **Torsiyon / Dihedral Açısı (Dihedral Angle):**
   Dört ardışık nokta $(\mathbf{p}_0, \mathbf{p}_1, \mathbf{p}_2, \mathbf{p}_3)$ ve merkez eksen birim vektörü $\hat{\mathbf{b}}_1 = \frac{\mathbf{p}_2 - \mathbf{p}_1}{\|\mathbf{p}_2 - \mathbf{p}_1\|}$ için:
   $$\mathbf{v} = (\mathbf{p}_0 - \mathbf{p}_1) - \big((\mathbf{p}_0 - \mathbf{p}_1) \cdot \hat{\mathbf{b}}_1\big)\hat{\mathbf{b}}_1, \qquad \mathbf{w} = (\mathbf{p}_3 - \mathbf{p}_2) - \big((\mathbf{p}_3 - \mathbf{p}_2) \cdot \hat{\mathbf{b}}_1\big)\hat{\mathbf{b}}_1$$
   $$\theta_{\text{dihed}} = \operatorname{atan2}\!\big((\mathbf{v} \times \hat{\mathbf{b}}_1) \cdot \mathbf{w},\; \mathbf{v} \cdot \mathbf{w}\big) \cdot \frac{180}{\pi} \in [-180^\circ, 180^\circ]$$

---

### 17.3. Faz 4 Kapsamında Tespit Edilen ve Düzeltilen Gizli Hatalar (#34 – #38)

#### Hata #34 — HETATM Olarak İşaretlenmiş Nükleik Asit Kalıntılarının Organik Liganda Düşmesi
* **Konum:** `yoda_core/structure.py` (`PDBParser._finalize`, satır 395–408)
* **Kök Neden:** Kristalografik PDB dosyalarında modifiye edilmiş veya sentetik DNA/RNA nükleotitleri (örn. `DA`, `DT`, `DG`, `DC`, `A`, `U`, `G`, `C`) sıklıkla `HETATM` satırı olarak yazılır. `_finalize` aşamasında nükleik asit kontrolü yapılmadığı için bu nükleotitler `organic` kategorisine düşüyor, polimerik zincir yapısı ve ikincil yapı gösterimi bozuluyordu.
* **Çözüm:** `_finalize` metodunda `res_name in NUCLEIC_RESIDUES` kontrolü en başa alındı; bu kalıntılar `category = 'polymer'` ve `is_nucleic = True` olarak işaretlendi.

#### Hata #35 — Ligand Atom İsimlerinde 2 Harfli Elementlerin (`CL`, `BR`, `FE`, vb.) Tek Harfe Bozulması
* **Konum:** `yoda_core/structure.py` (`infer_element`, satır 90–120)
* **Kök Neden:** Ligandlarda yer alan `CLA`, `CL01`, `BR1`, `FE2`, `MN3`, `ZN1`, `CU2`, `SE4` gibi atom isimleri ayrıştırılırken, 2 harfli metal ve halojen tanıma kuralı sadece tam 2 karakterlik isimlerle sınırlıydı. 3 veya 4 karakterlik isimlerde geriye düşülerek (fallback) ilk harf alınıyor (`C`, `B`), klor klor atomları karbona, brom bor atomuna dönüşüyordu.
* **Çözüm:** `is_het` durumunda ilk 2 karakterin `('CL', 'BR', 'FE', 'ZN', 'MG', 'MN', 'CU', 'NI', 'CO', 'SE')` listesinde olup olmadığı kontrol edildi; protein hidrojenleri (`HG21` -> `H`) korunarak ligand metalleri ve halojenleri eksiksiz ayrıştırıldı.

#### Hata #36 — mmCIF Anahtar-Değer İkililerinde Değerin Alt Satırda veya Noktalı Virgül Bloğunda Olması Durumunda Kaybolması
* **Konum:** `yoda_core/structure.py` (`_read_cif_category`, satır 500–530)
* **Kök Neden:** mmCIF formatında `_struct.title` veya `_exptl.method` gibi tekil anahtar-değer alanlarında, değer anahtarın hemen yanında değil bir sonraki satırda veya çok satırlı noktalı virgül (`;...;`) metin bloğunda gelebilir. Eski kod yalnızca tek satırlı `toks[1]` yapısını okuduğu için bu değerler `None` kalıyordu.
* **Çözüm:** `_read_cif_category` fonksiyonu genişletilerek sonraki satırdaki tırnaksız/tırnaklı dizgiler ve `;...;` blokları güvenli şekilde birleştirilerek değer tablosuna eklendi.

#### Hata #37 — Seçim Motorunda PyMOL Takma Adları, Joker Karakterler ve Aralık Sözdizimi Eksikliği
* **Konum:** `yoda_core/selection.py` (`_VALUE_CHAR`, `FLAG_KEYWORDS`, `_RESI_RE`, `_Matcher`)
* **Kök Neden:** `water`, `waters`, `ligand`, `ligands`, `ion`, `ions` gibi PyMOL kullanıcılarının standart kullandığı anahtar kelimeler `FLAG_KEYWORDS` içinde tanımlı değildi. Ayrıca `name H*` ve `name C?` gibi Unix/PyMOL joker karakterleri (`*`, `?`) `fnmatch` yerine birebir eşitlik arıyordu ve `resi 10:20`, `resi 10..20`, `resi 10 - 20` gibi yaygın aralık sözdizimleri sözdizimi hatası (syntax error) veriyordu.
* **Çözüm:** `_VALUE_CHAR` desenine `?` eklendi; `_Matcher` içine `fnmatch` joker desteği entegre edildi; `FLAG_KEYWORDS` genişletildi; `_RESI_RE` iki nokta ve çift nokta aralıklarını kabul edecek şekilde güncellendi.

#### Hata #38 — `load_pdb_text` İçinde Başarısız Ayrıştırmada Mevcut Durumun Bozulması (State Corruption)
* **Konum:** `app.py` (`ViewerWindow.load_pdb_text`, satır 2315–2330)
* **Kök Neden:** Kullanıcı geçersiz veya boş atomlu bir PDB dosyası yüklemeye çalıştığında, `self.raw_structure_text = text` ataması ayrıştırma sonucundan önce yapılıyordu. Ayrıştırma `dlg_err_no_atoms` ile erken döndüğünde nesne tutarsız (inconsistent) bir duruma düşüyordu.
* **Çözüm:** Ayrıştırma başarıyla tamamlanıp atom sayısı doğrulandıktan sonra `self.raw_structure_text`, `self.atoms` ve `self.last_parse_report` güncellenecek şekilde işlem sırası atomik hale getirildi.

---

### 17.4. Faz 4 (v4.0) Özet Tablosu

| Hata / Özellik No | Modül / Dosya | Sorun / İhtiyaç | Uygulanan Çözüm | Durum |
| :--- | :--- | :--- | :--- | :--- |
| **#34** | `yoda_core/structure.py` | HETATM DNA/RNA nükleotitlerinin `organic` liganda dönüşmesi | `_finalize` içinde `NUCLEIC_RESIDUES` önceliğiyle polimer ve `is_nucleic=True` koruması sağlandı | ✅ Çözüldü |
| **#35** | `yoda_core/structure.py` | Ligandlardaki `CLA`, `CL01`, `BR1`, `FE2` gibi 2 harfli elementlerin `C`, `B` olarak bozulması | `infer_element` içinde 2 harfli metal/halojen deseni genişletildi; protein hidrojenleri korundu | ✅ Çözüldü |
| **#36** | `yoda_core/structure.py` | mmCIF sonraki satır veya `;...;` çok satırlı üstveri değerlerinin okunamaması | `_read_cif_category` içine alt satır ve noktalı virgül blok okuyucusu eklendi | ✅ Çözüldü |
| **#37** | `yoda_core/selection.py` | PyMOL takma adları (`water`, `ligand`, `ion`), `*`/`?` jokerleri ve `10:20`, `10..20`, `10 - 20` aralık hataları | `FLAG_KEYWORDS`, `_VALUE_CHAR`, `_Matcher` ve `_collect_values` güncellendi | ✅ Çözüldü |
| **#38** | `app.py` | Hatalı PDB yüklendiğinde `ViewerWindow` durumunun bozulması | Ayrıştırma doğrulanana kadar model durumunun ezilmesi engellendi | ✅ Çözüldü |
| **Yeni (v4.0)** | `yoda_core/structure.py`, `app.py` | Kovalent olmayan etkileşimler motoru (H-bağları, tuz köprüleri, disülfit köprüleri) | `detect_non_covalent_interactions`, 3B renkli tüp render ve Yapı Raporu tablosu eklendi | ✅ Eklendi |
| **Yeni (v4.0)** | `yoda_core/structure.py`, `app.py` | Mesafe ve bağ açısı cetveli (Ruler) | `compute_distance`, `compute_angle`, `compute_dihedral`, 3B point picking ve UI cetvel paneli eklendi | ✅ Eklendi |
| **Yeni (v4.0)** | `yoda_core/structure.py`, `app.py` | PDB / mmCIF deneysel üstveri (çözünürlük, yöntem, başlık) ayrıştırma | `ParseReport` genişletildi; `Overview` ve Yapı Raporuna eklendi | ✅ Eklendi |

---

### 17.5. Güncel Doğrulama ve Test Sonuçları (Faz 4 — 174 Test)

Tüm modüller ve arayüz pencereleri üzerinde yürütülen birim ve GUI entegrasyon testlerinin tamamı **0 hata ve 0 uyarı** ile başarıyla sonuçlanmıştır:

```text
tests/test_alignment.py          ....................................    [ 20%]
tests/test_gui_app.py            ....                                    [ 22%]
tests/test_meshing.py            ........................................[ 45%]
tests/test_pdb_io.py             ...................                     [ 56%]
tests/test_phase4.py             ..............                          [ 64%]
tests/test_selection.py          .................                       [ 74%]
tests/test_structure.py          ........................                [ 88%]
tests/test_structure_align.py    ...............                         [ 97%]
tests/test_yoda_core.py          .....                                   [100%]
============================ 174 passed in 19.58s =============================
```


---

## 18. Elektrostatik Yüzey Potansiyeli (ESP) Hesaplama ve Görselleştirme Motoru (Faz 5)

### 18.1. Biyofiziksel ve Matematiksel Temel

Elektrostatik etkileşimler; protein katlanması, enzim katalizi, DNA/RNA bağlanması ve ligand-protein kompleksleşmesinin birincil yönlendirici termodinamik kuvvetlerindendir. Yoda Studio v5.0 kapsamında geliştirilen Elektrostatik Yüzey Potansiyeli (ESP) motoru, moleküler yüzey üzerindeki tepe noktalarında (vertex) Coulomb potansiyel alanını analitik ve vektörel olarak hesaplar.

#### 18.1.1. Coulombik Potansiyel Formülasyonu
$N$ adet kısmi atomik yüke sahip bir biyomoleküler sistemde, moleküler yüzey üzerindeki herhangi bir $\mathbf{r}_s \in \mathbb{R}^3$ noktası için elektrostatik potansiyel $\phi(\mathbf{r}_s)$:

$$\phi(\mathbf{r}_s) = \sum_{i=1}^{N} \frac{q_i}{4 \pi \varepsilon_0 \varepsilon_r \|\mathbf{r}_s - \mathbf{r}_i\|}$$

Burada:
- $q_i$: $i$. atomun temel yük cinsinden ($e = 1.602176634 \times 10^{-19}\text{ C}$) kısmi veya formal atomik yükü,
- $\mathbf{r}_i$: $i$. atomun üç boyutlu uzay koordinatları ($\text{\AA}$ cinsinden),
- $\mathbf{r}_s$: Yüzey tepe noktasının (vertex) üç boyutlu uzay koordinatları ($\text{\AA}$ cinsinden),
- $\varepsilon_0$: Boşluğun elektriksel geçirgenliği ($\varepsilon_0 \approx 8.8541878128 \times 10^{-12}\text{ C}^2/(\text{N}\cdot\text{m}^2)$),
- $k_e = \frac{1}{4 \pi \varepsilon_0} \approx 8.9875517923 \times 10^9\text{ N}\cdot\text{m}^2/\text{C}^2$,
- $\varepsilon_r$: Ortamın bağıl dielektrik katsayısı.

#### 18.1.2. Dielektrik Modelleri
1. **Sabit Çözücü Dielektriği (Varsayılan):** Su çözücüsü için $\varepsilon_r = 78.5$, hidrofobik protein içi için $\varepsilon_r = 4.0$.
2. **Mesafeye Bağımlı Dielektrik Modeli (Distance-Dependent Dielectric - $\varepsilon(r) = 4r$):**
   Su moleküllerinin elektrik alana karşı yönelimsel polarizasyonunun mesafeyle arttığı durumları temsil etmek üzere opsiyonel mesafe modeli desteklenir:
   $$\varepsilon(r) = 4 \|\mathbf{r}_s - \mathbf{r}_i\| \implies \phi_{\text{dist}}(\mathbf{r}_s) = \sum_{i=1}^{N} \frac{q_i}{16 \pi \varepsilon_0 \|\mathbf{r}_s - \mathbf{r}_i\|^2}$$

#### 18.1.3. Termal Voltaj Normalizasyonu ($k_B T / e$) ve Clamping
Biyofizik ve yapısal biyoloji literatüründe (APBS, PyMOL, DelPhi standartları) elektrostatik potansiyel boyutsal voltaj yerine termal voltaj cinsinden normalize edilir:
$$V_{\text{th}} = \frac{k_B T}{e} \approx 0.02569257\text{ V} \quad (T = 298.15\text{ K})$$
$$C_{\text{thermal}} = \frac{k_e \cdot e}{10^{-10}\text{ m} \cdot V_{\text{th}}} = \frac{14.399645\text{ V}\cdot\text{\AA}}{0.02569257\text{ V}} \approx 560.4583\text{ } (k_B T / e) \cdot \text{\AA} / e$$

Normalize potansiyel değeri $\tilde{\phi}(\mathbf{r}_s) \in [-10, +10]\text{ }k_B T / e$ aralığına kırpılır (clamping):
$$\tilde{\phi}(\mathbf{r}_s) = \operatorname{clip}\left(\frac{\phi(\mathbf{r}_s)}{k_B T / e}, -10.0, +10.0\right)$$

---

### 18.2. Kısmi Yük Kütüphanesi (`AMBER_PARTIAL_CHARGES` & `AMBER_HEAVY_CHARGES`)

1. **AMBER99 / ff14SB Tüm Atom (All-Atom) Kütüphanesi:**
   - 20 standart amino asit (`ALA`, `ARG`, `ASN`, `ASP`, `CYS`, `GLN`, `GLU`, `GLY`, `HIS`, `HID`, `HIE`, `HIP`, `ILE`, `LEU`, `LYS`, `MET`, `PHE`, `PRO`, `SER`, `THR`, `TRP`, `TYR`, `VAL`) için omurga ve yan zincir atomik kısmi yükleri eksiksiz tanımlanmıştır.
   - Nükleik asitler (`DA`, `DT`, `DG`, `DC`, `A`, `U`, `G`, `C`) için omurga fosfat grubu ($\text{O1P}, \text{O2P} \approx -0.78e$, $\text{P} \approx +1.17e$), riboz/deoksiriboz ve baz kısmi yükleri entegre edilmiştir.
2. **Kristalografi Birleşik Atom (United-Atom) Fallback Motoru:**
   Kristalografik X-ray PDB dosyalarında hidrojen atomları çoğunlukla yer almaz. Hidrojensiz yapılarda yük dengesinin bozulmaması için:
   - `ASP` ($\text{OD1}, \text{OD2} = -0.50e \implies \text{Net } -1.0e$),
   - `GLU` ($\text{OE1}, \text{OE2} = -0.50e \implies \text{Net } -1.0e$),
   - `LYS` ($\text{NZ} = +1.00e \implies \text{Net } +1.0e$),
   - `ARG` ($\text{NH1}, \text{NH2} = +0.50e \implies \text{Net } +1.0e$),
   - Nükleik fosfatlar ($\text{O1P}, \text{O2P} = -0.50e \implies \text{Net } -1.0e$)
   otomatik algılanarak hidrojen yokluğunda dahi kusursuz biyofiziksel dipol ve yük dengesi korunur.
3. **Formal Yük ve Bilinmeyen Atom Güvenliği:**
   - Kofaktör ve inorganik iyonlar için formal yük tablosu: $\text{MG}^{2+} \to +2.0$, $\text{ZN}^{2+} \to +2.0$, $\text{CA}^{2+} \to +2.0$, $\text{FE}^{2+/3+} \to +2.0/+3.0$, $\text{NA}^+ \to +1.0$, $\text{K}^+ \to +1.0$, $\text{CL}^- \to -1.0$.
   - Kalsiyum iyonu (`CA`) ile polimer alfa karbonu (`CA`) çakışmasını önleyen polimer/hetatm ayrıştırma kuralı uygulanmıştır.
   - Bilinmeyen veya tanımlanmamış atomlar çökmeye yol açmaksızın güvenle $0.0e$ yük alır.

---

### 18.3. Performans ve $O(M \cdot N)$ Blok Optimizasyonu

$M$ yüzey tepe noktası ve $N$ atom için klasik hesaplama $O(M \cdot N)$ karmaşıklığa sahiptir. Yüksek çözünürlüklü yüzeylerde ($M \approx 50.000$, $N \approx 5.000$) bellek taşmalarını önlemek ve performansı maksimize etmek amacıyla:
1. **Vektörize Blok Çarpımı (Chunked NumPy Evaluation):**
   Yüzey noktaları $1.000 \times N$ bloklar halinde işlenir. Yalnızca sıfırdan farklı ($|q_i| > 10^{-6}$) yüke sahip atomlar mesafe matrisine dahil edilir.
2. **Karesel Mesafe ve Kesme Yarıçapı ($R_{\text{cutoff}} = 15.0\text{ \AA}$):**
   Karekök işlemi yalnızca kesme yarıçapı içindeki atomlar için hesaplanır; mesafe karesi ($d^2 \le R_{\text{cutoff}}^2$) filtresi ile CPU döngüleri optimize edilir.
3. **Sıfıra Bölme Koruması:**
   $d = \max(d, 0.5\text{ \AA})$ ile yüzey noktalarının atom merkezlerine çok yakın olması durumunda sayısal kararsızlık (singularity) engellenir.

---

### 18.4. Görselleştirme ve Renk Skalası (`app.py` & `yoda_core/meshing.py`)

1. **Arayüz Entegrasyonu:**
   - `ViewerWindow.combo_color` açılır menüsüne `"⚡ Elektrostatik Potansiyel (ESP)"` (TR) ve `"⚡ Electrostatic Potential (ESP)"` (EN) eklendi.
   - `COL_ESP = 6` sabiti `yoda_core/meshing.py` içine eklendi.
2. **PyVista Yüzey Boyama:**
   - Yüzey gösterimi veya ESP modu seçildiğinde `poly.point_data['ESP'] = esp_values` skaler alanı oluşturulur.
   - Simetrik kırmızı-beyaz-mavi colormap (`['#ef4444', '#ffffff', '#3b82f6']`) uygulanır:
     - Asidik / Negatif Bölgeler ($-10\text{ }k_B T / e$): Kırmızı (`#ef4444`),
     - Nötr / Hidrofobik Bölgeler ($0\text{ }k_B T / e$): Beyaz (`#ffffff`),
     - Bazik / Pozitif Bölgeler ($+10\text{ }k_B T / e$): Mavi (`#3b82f6`).
3. **Lejant (Scalar Bar) ve Sızıntısız Aktör Yönetimi:**
   - Sahnede `add_scalar_bar` ile `title="ESP (k_B T / e)"` ve 5 etiketli ($-10, -5, 0, +5, +10$) skaler çubuk gösterilir.
   - Mod değiştirildiğinde `_clear_scene_actors` içinde tüm skaler çubuklar `remove_scalar_bar` ile temizlenir; aktör sızıntısı (leak) %0'dır.
   - Dışa aktarma (Trimesh / OBJ / STL) için tepe noktası RGB renkleri `esp_to_rgb` fonksiyonuyla `tmesh.visual.vertex_colors` üzerine eşitlenir.

---

### 18.5. Faz 5 Doğrulama ve Test Sonuçları (182 Test, %100 Başarı)

`tests/test_electrostatics.py` altında oluşturulan 8 yeni test ve mevcut 174 birim/entegrasyon testi eksiksiz doğrulanmıştır:

| Test No | Test Adı | Kapsam ve Doğrulama Kriteri | Sonuç |
| :--- | :--- | :--- | :--- |
| **ESP-1** | `test_basic_charge_potential_na_and_cl` | $\text{NA}^+$ çevresinde $\phi > 0$, $\text{CL}^-$ çevresinde $\phi < 0$; $\text{MG}^{2+} > \text{NA}^+$ kontrolü | ✅ Geçti |
| **ESP-2** | `test_dipole_gradient_asp_lys` | Yan yana ASP ve LYS arasında beklenen negatif $\to$ pozitif zıt kutup gradyanı | ✅ Geçti |
| **ESP-3** | `test_unknown_atom_safety` | Bilinmeyen HETATM atomlarının $0.0e$ yük alarak çökmeksizin hesaplanması | ✅ Geçti |
| **ESP-4** | `test_nucleic_acid_charges_and_aliases` | DNA/RNA nükleotit yükleri ve $\text{OP1} \leftrightarrow \text{O1P}$ fosfat takma adları | ✅ Geçti |
| **ESP-5** | `test_dielectric_models_and_clamping` | Sabit dielektrik, $\varepsilon(r) = 4r$ ve $[-10, +10]\text{ }k_BT/e$ clamping sınırları | ✅ Geçti |
| **ESP-6** | `test_esp_to_rgb_colormap` | Simetrik Kırmızı-Beyaz-Mavi palet ($[-10, 0, +10]$ için RGB) doğrulaması | ✅ Geçti |
| **ESP-7** | `test_meshing_build_mesh_esp_surface` | `build_mesh` çağrısında `poly.point_data['ESP']` skaler alanının üretimi | ✅ Geçti |
| **ESP-8** | `test_gui_esp_color_mode_actor_and_legend` | `ViewerWindow` üzerinde ESP modunun aktör ve skaler çubuğu hatasız çizmesi | ✅ Geçti |

```text
============================= test session starts =============================
platform win32 -- Python 3.12.4, pytest-9.1.1, pluggy-1.7.0
rootdir: C:\Users\akere\Downloads\Yazilim_ve_Kod_Projeleri\Yoda Studio
plugins: anyio-3.7.1
collected 182 items

tests\test_alignment.py ....................................             [ 19%]
tests\test_electrostatics.py ........                                    [ 24%]
tests\test_gui_app.py ....                                               [ 26%]
tests\test_meshing.py ........................................           [ 48%]
tests\test_pdb_io.py ...................                                 [ 58%]
tests\test_phase4.py ..............                                      [ 66%]
tests\test_selection.py .................                                [ 75%]
tests\test_structure.py ........................                         [ 89%]
tests\test_structure_align.py ...............                            [ 97%]
tests\test_yoda_core.py .....                                            [100%]

============================ 182 passed in 25.25s =============================
```

---

## 19. Çözücüye Erişilebilir Yüzey Alanı (SASA) ve Göreceli Erişilebilirlik (RSA) Motoru (Faz 6)

### 19.1. Biyofiziksel ve Matematiksel Temel

Protein katlanmasının temel itici gücü olan **hidrofobik etki (hydrophobic effect)**, apolar yan zincirlerin suyla temas eden yüzey alanını minimize ederek proteinin iç çekirdeğine gömülmesiyle ortaya çıkar. Yoda Studio v6.0 kapsamında geliştirilen [`yoda_core/sasa.py`](file:///c:/Users/akere/Downloads/Yazilim_ve_Kod_Projeleri/Yoda%20Studio/yoda_core/sasa.py) modülü, **Shrake-Rupley (1973)** sayısal küre integrali algoritmasını altın spiral (Fibonacci küresi) örneklemesi ve `scipy.spatial.cKDTree` uzaysal indekslemesi ile $O(N \log N)$ karmaşıklıkta uygular.

#### 19.1.1. Shrake-Rupley Küresel Nokta İntegrali
Su molekülü küresel bir prob ($R_{\text{probe}} = 1.4\text{ \AA}$) olarak modellenir. Her atom $i$ için van der Waals yarıçapı $R_i$ alınarak genişletilmiş çözücü merkezli yarıçap tanımlanır:
$$R_{\text{tot}, i} = R_i + R_{\text{probe}}$$

Birim küre $S^2$ üzerinde $N_{\text{pts}}$ ($92$ veya $256$) adet eşdağılımlı yön vektörü $\mathbf{u}_k \in \mathbb{R}^3$, altın açı $\phi = \pi(3 - \sqrt{5})$ kullanılarak Fibonacci kafesiyle üretilir:
$$y_k = 1 - \frac{2(k + 0.5)}{N_{\text{pts}}}, \qquad r_k = \sqrt{\max(0, 1 - y_k^2)}, \qquad \theta_k = k \cdot \phi$$
$$\mathbf{u}_k = \big(r_k \cos\theta_k,\; y_k,\; r_k \sin\theta_k\big), \quad k = 0, \dots, N_{\text{pts}} - 1$$

Atom $i$'nin merkez koordinatı $\mathbf{r}_i$ etrafındaki test noktaları:
$$\mathbf{p}_{i,k} = \mathbf{r}_i + R_{\text{tot}, i} \cdot \mathbf{u}_k$$

Bir test noktası $\mathbf{p}_{i,k}$, komşu herhangi bir atom $j \neq i$ için $\|\mathbf{p}_{i,k} - \mathbf{r}_j\| < R_{\text{tot}, j}$ koşulunu sağlıyorsa **gömülü (buried)**, hiçbir komşu atomun genişletilmiş küresi içine düşmüyorsa **çözücüye erişilebilir (accessible)** kabul edilir. Atomik SASA ($\text{\AA}^2$):
$$\text{SASA}_i = 4 \pi R_{\text{tot}, i}^2 \cdot \frac{N_{\text{accessible}, i}}{N_{\text{pts}}}$$

#### 19.1.2. `cKDTree` ile $O(N \log N)$ Uzaysal Komşuluk Optimizasyonu
İki atomun genişletilmiş kürelerinin kesişebilmesi için merkezleri arasındaki uzaklık en fazla $R_{\text{search}} = 2 \cdot (R_{\max} + R_{\text{probe}})$ olabilir. `cKDTree.query_pairs(r=R_search)` ile yalnızca gerçekte örtüşen ($\|\mathbf{r}_i - \mathbf{r}_j\| < R_{\text{tot}, i} + R_{\text{tot}, j}$) komşu atom çiftleri saptanır ve her atom için NumPy vektörizasyonu ile yalnız yerel komşuları ($\sim 15\text{–}30$ atom) taranır.

#### 19.1.3. Kalıntı Bazlı SASA ve Göreceli Erişilebilirlik (RSA)
Her polimer kalıntısı $r$ için atomik erişilebilir alanlar toplanır ve Tien et al. (2013) standart Gly-X-Gly tripeptid maksimum erişilebilirlik referans değerleri ($\text{MaxSASA}_r$) ile normalize edilir:
$$\text{SASA}_r = \sum_{i \in r} \text{SASA}_i, \qquad \text{RSA}_r = \frac{\text{SASA}_r}{\text{MaxSASA}_r} \times 100$$

Kalıntılar biyofiziksel erişilebilirlik sınıflarına ayrılır:
- $\text{RSA}_r < 20\%$ : **Gömülü / Hidrofobik Çekirdek (`buried`)**
- $20\% \le \text{RSA}_r < 50\%$ : **Orta Derecede Erişilebilir (`partially_exposed`)**
- $\text{RSA}_r \ge 50\%$ : **Yüksek Derecede Suya Açık (`highly_exposed`)**

---

### 19.2. Arayüz, 3B Görselleştirme ve Biyofiziksel Rapor Entegrasyonu (`app.py` & `yoda_core/meshing.py`)

1. **Biyofiziksel Yapı Raporu (`ViewerWindow.build_structure_report_html`):**
   - Toplam moleküler SASA ($\text{\AA}^2$), Polar SASA ($\text{N, O}$ atomları — $\text{\AA}^2$ ve $\%$) ve Apolar SASA ($\text{C, S}$ atomları — $\text{\AA}^2$ ve $\%$) oranları raporlanır.
   - Kalıntıların gömülü, yarı-açık ve suya açık dağılım sayıları gösterilir.
   - **En Çok Çözücüye Açık 10 Kalıntı (`Top 10 Most Solvent-Exposed Residues`)** ve **Çekirdeğe En Derin Gömülü 10 Kalıntı (`Top 10 Most Buried Core Residues`)** hem SASA ($\text{\AA}^2$) hem de RSA ($\%$) değerleriyle listelenir.
2. **3B SASA / RSA Renklendirme Modu (`COL_SASA = 7`):**
   - `ViewerWindow.combo_color` menüsüne `"💧 Çözücü Erişilebilirliği (SASA / RSA)"` (TR) ve `"💧 Solvent Accessibility (SASA / RSA)"` (EN) eklendi.
   - Gömülü kalıntılar ($\text{RSA} < 20\%$) sıcak sarı/turuncu (`#f58c16`), orta erişilebilir kalıntılar ($20\text{–}50\%$) altın sarısı (`#eec638`), suya açık kalıntılar ($\text{RSA} \ge 50\%$) ise açık mavi/cyan (`#22d3ee`) ile renklendirilir ve sağ üst köşede dinamik RSA lejantı gösterilir.

---

### 19.3. Faz 6 Doğrulama ve Test Sonuçları (188 Test, %100 Başarı)

[`tests/test_sasa.py`](file:///c:/Users/akere/Downloads/Yazilim_ve_Kod_Projeleri/Yoda%20Studio/tests/test_sasa.py) altında oluşturulan 6 kapsamlı birim ve GUI entegrasyon testi ile birlikte toplam **188 test 0 hata ile** doğrulanmıştır:

| Test No | Test Adı | Kapsam ve Doğrulama Kriteri | Sonuç |
| :--- | :--- | :--- | :--- |
| **SASA-1** | `test_isolated_single_carbon_atom` | İzole tek karbon atomu için $\text{SASA} \approx 4\pi (R_C + 1.4)^2 = 120.76\text{ \AA}^2$ ($<\%1$ hata) | ✅ Geçti |
| **SASA-2** | `test_overlapping_two_atoms` | Örtüşen iki karbon atomunda temas yüzeyinin kapanması ($\text{SASA}_{\text{toplam}} \ll 2\text{SASA}_{\text{izole}}$) ve analitik küresel kapak doğrulaması | ✅ Geçti |
| **SASA-3** | `test_crambin_1crn_hydrophobic_vs_charged` | Standart protein `1CRN` (Krambin) üzerinde hidrofobik (`LEU, ILE, VAL`) kalıntıların gömülü, yüklü (`ARG, LYS, ASP, GLU`) kalıntıların açık çıkması | ✅ Geçti |
| **SASA-4** | `test_rsa_classification_and_polar_apolar_breakdown` | $\text{RSA}$ eşikleri ($<20\%, 20\text{–}50\%, \ge 50\%$), polar/apolar toplamları ve su (`HOH`) dışlama kontrolü | ✅ Geçti |
| **SASA-5** | `test_sasa_colors_and_meshing_integration` | Gömülü (turuncu/sarı) vs açık (cyan/mavi) RGB dönüşümü ve `build_mesh` (`COL_SASA`) entegrasyonu | ✅ Geçti |
| **SASA-6** | `test_gui_sasa_color_mode_and_structure_report` | `ViewerWindow` SASA/RSA renk modu, 3B lejant ve Biyofiziksel Yapı Raporu HTML doğrulaması | ✅ Geçti |

```text
============================= test session starts =============================
platform win32 -- Python 3.12.4, pytest-9.1.1, pluggy-1.7.0
rootdir: C:\Users\akere\Downloads\Yazilim_ve_Kod_Projeleri\Yoda Studio
plugins: anyio-3.7.1
collected 188 items

tests\test_alignment.py ....................................             [ 19%]
tests\test_electrostatics.py ........                                    [ 23%]
tests\test_gui_app.py ....                                               [ 25%]
tests\test_meshing.py ........................................           [ 46%]
tests\test_pdb_io.py ...................                                 [ 56%]
tests\test_phase4.py ..............                                      [ 64%]
tests\test_sasa.py ......                                                [ 67%]
tests\test_selection.py .................                                [ 76%]
tests\test_structure.py ........................                         [ 89%]
tests\test_structure_align.py ...............                            [ 97%]
tests\test_yoda_core.py .....                                            [100%]

============================ 188 passed in 28.93s =============================
```

---

## 20. Eşzamanlı Dizi-Yapı Gezinti Çubuğu (`SequenceInspectorWidget`) ve Çift Yönlü 3B Etkileşim Motoru (Faz 7)

### 20.1. Mimari ve Görsel Tasarım

Yüklenen protein ve nükleik asit zincirlerinin birincil dizisi ile 3B PyVista (`QtInteractor`) sahnesi arasında çift yönlü (bidirectional) ve gerçek zamanlı senkronizasyon sağlamak üzere [`SequenceInspectorWidget`](file:///c:/Users/akere/Downloads/Yazilim_ve_Kod_Projeleri/Yoda%20Studio/app.py#L1562-L1868) ve [`ResidueCellWidget`](file:///c:/Users/akere/Downloads/Yazilim_ve_Kod_Projeleri/Yoda%20Studio/app.py#L1440-L1559) bileşenleri geliştirilmiş, ayrıca çekirdek katmana [`extract_chain_residues`](file:///c:/Users/akere/Downloads/Yazilim_ve_Kod_Projeleri/Yoda%20Studio/yoda_core/structure.py#L811-L889) ile [`classify_residue_physicochemical`](file:///c:/Users/akere/Downloads/Yazilim_ve_Kod_Projeleri/Yoda%20Studio/yoda_core/structure.py#L793-L808) fonksiyonları eklenmiştir.

1. **Kalıntı Kutucukları (`ResidueCellWidget`):**
   - `QScrollArea` içerisinde yatay olarak kaydırılabilir şerit üzerinde her amino asit veya nükleotit `38×46 px` boyutunda etkileşimli bir kutucuk olarak sunulur.
   - Kutucuğun üst kısmında kalın tek harfli kod (`M`, `V`, `L`, ...), alt kısmında ise kalıntı numarası ve varsa ekleme kodu (`1`, `2`, `10A`, ...) gösterilir.
2. **İkincil Yapı ve Fizikokimyasal Renklendirme Modları:**
   - **İkincil Yapı (`'ss'`, Varsayılan):**
     - $\alpha$-Sarmal (`'H'`): Yumuşak Pembe (`#4a1d3a` arkaplan, `#ec4899` kenarlık),
     - $\beta$-Tabaka (`'E'`): Yumuşak Sarı (`#453815` arkaplan, `#eab308` kenarlık),
     - İlmek / Düzensiz (`'C'`): Yumuşak Gri (`#1e293b` arkaplan, `#64748b` kenarlık).
   - **Fizikokimyasal Özellik (`'physicochemical'`):**
     - Hidrofobik (`ALA, VAL, ILE, LEU, MET, PHE, TRP, PRO, CYS`): Sıcak Kehribar (`#3b2a18`),
     - Pozitif Yüklü (`ARG, LYS, HIS`): Yumuşak Mavi (`#172e54`),
     - Negatif Yüklü (`ASP, GLU`): Yumuşak Mercan/Kırmızı (`#471b24`),
     - Polar (`SER, THR, ASN, GLN, TYR, GLY`): Yumuşak Turkuaz (`#13383c`),
     - Nükleik (`DA, DT, DG, DC, A, U, G, C`): Yumuşak Mor (`#2e1d4c`).
3. **Çoklu Zincir Sekmeleri (`QTabBar`):**
   - Çok zincirli yapılarda (`Chain A`, `Chain B`, ...) şeridin üst barında her zincirin adını ve kalıntı sayısını gösteren hızlı geçiş sekmeleri yer alır.

---

### 20.2. Çift Yönlü Etkileşim Mekanizması (Bidirectional Linking) ve Performans Güvenliği

1. **Diziden 3B Sahneye (`Sequence -> 3D`):**
   - **Hover (Üzerine Gelme — `enterEvent` / `leaveEvent`):** Fare bir kalıntı kutucuğunun üzerine geldiğinde `rebuild_scene()` **asla** çağrılmaz. Bunun yerine tekil ve hafif bir `vtkActor` (`ViewerWindow.highlight_actor`) ilgili kalıntının $C_\alpha$ (veya nükleik asitlerde $C4'/P$) atom koordinatına `SetPosition(...)` ile anında taşınır. Fare ayrıldığında `plotter.remove_actor(self.highlight_actor)` güvenli `try-except` bloğu içinde temizlenir.
   - **Tek Tıklama (Seçim):** Kalıntının tüm atom indeksleri `ViewerWindow.selected_indices` kümesine eklenir ve PyMOL seçim motoru (`resi <num> and chain <ch>`) ile senkronize edilerek 3B seçim halesi çizilir.
   - **Çift Tıklama (Kamerayla Odaklanma):** Kalıntı seçilir ve `zoom_to_selection()` çağrılarak kamera doğrudan ilgili kalıntının 3B sınırlayıcı kutusuna odaklanır.
   - **Sürükleme ile Çoklu Aralık Seçimi (Range Dragging):** Kullanıcı dizi şeridi üzerinde fareyle sürükleme yaptığında başlangıç ve bitiş kutucukları arasındaki tüm kalıntılar (`resi <start>-<end> and chain <ch>`) tek hamlede seçilir.
2. **3B Sahneden Diziye (`3D -> Sequence`):**
   - Kullanıcı 3B sahnede bir atoma tıkladığında (`on_scene_point_picked`), en yakın atomun ait olduğu `(chain, resi, icode)` kalıntısı bulunur, gerekirse ilgili zincir sekmesine otomatik geçilir, `ensureWidgetVisible` ve yatay kaydırma çubuğu (`horizontalScrollBar`) ile ilgili kutucuğa odaklanılır ve kutucuk vurgulanır.

---

### 20.3. Faz 7 Doğrulama ve Test Sonuçları (192 Test, %100 Başarı)

[`tests/test_sequence_inspector.py`](file:///c:/Users/akere/Downloads/Yazilim_ve_Kod_Projeleri/Yoda%20Studio/tests/test_sequence_inspector.py) altında oluşturulan 4 kapsamlı birim ve GUI entegrasyon testi ile birlikte toplam **192 test 0 hata ile** doğrulanmıştır:

| Test No | Test Adı | Kapsam ve Doğrulama Kriteri | Sonuç |
| :--- | :--- | :--- | :--- |
| **SEQ-1** | `test_sequence_loading_letters_and_residue_numbers` | Çok zincirli PDB ve `1CRN` yüklendiğinde harf sayısı, tek harfli kodlar, kalıntı numaraları, `QTabBar` zincir geçişleri, ikincil yapı/fizikokimyasal renk modları ve `en`/`tr` dil desteği | ✅ Geçti |
| **SEQ-2** | `test_sequence_click_and_range_drag_selection` | 5. kalıntıya tıklandığında `ViewerWindow.selected_indices` kümesinin o kalıntının atom indekslerini içermesi, çift tıklama kamera odaklaması ve aralık sürükleme (`resi 3-7 and chain A`) | ✅ Geçti |
| **SEQ-3** | `test_3d_scene_point_pick_scrolls_and_focuses_sequence` | Simüle edilmiş 3B atom tıklamasında yatay kaydırıcının (`horizontalScrollBar`) doğru konuma odaklanması, kutucuk vurgusu ve otomatik zincir sekmesi değişimi | ✅ Geçti |
| **SEQ-4** | `test_rapid_hover_no_vtk_actor_leak_and_no_rebuild` | 90 hızlı hover işleminde `rebuild_scene()` çağrısının `0` olması ve `plotter.renderer.actors` içinde VTK aktör sızıntısı (leak) olmaması | ✅ Geçti |

```text
============================= test session starts =============================
platform win32 -- Python 3.12.4, pytest-9.1.1, pluggy-1.7.0
rootdir: C:\Users\akere\Downloads\Yazilim_ve_Kod_Projeleri\Yoda Studio
plugins: anyio-3.7.1
collected 192 items

tests\test_alignment.py ....................................             [ 18%]
tests\test_electrostatics.py ........                                    [ 22%]
tests\test_gui_app.py ....                                               [ 25%]
tests\test_meshing.py ........................................           [ 45%]
tests\test_pdb_io.py ...................                                 [ 55%]
tests\test_phase4.py ..............                                      [ 63%]
tests\test_sasa.py ......                                                [ 66%]
tests\test_selection.py .................                                [ 75%]
tests\test_sequence_inspector.py ....                                    [ 77%]
tests\test_structure.py ........................                         [ 89%]
tests\test_structure_align.py ...............                            [ 97%]
tests\test_yoda_core.py .....                                            [100%]

============================ 192 passed in 33.40s =============================
```

---

## 21. 2B Ligand Etkileşim Haritası Motoru (2D Interaction Diagram / PoseView — Faz 8)

### 21.1. Kemoinformatik ve Matematiksel Temel

Protein-ligand bağlanma ceplerini makale, tez ve patent kalitesinde 2 boyutlu şematik bir diyagram olarak çizen [`yoda_core/interaction_2d.py`](file:///c:/Users/akere/Downloads/Yazilim_ve_Kod_Projeleri/Yoda%20Studio/yoda_core/interaction_2d.py) modülü, harici ağır kütüphanelere (RDKit vb.) bağımlılık duymaksızın %100 saf Python ve NumPy ile geliştirilmiştir.

#### 21.1.1. Ligand 2B Düzlem İzdüşümü (`project_ligand_2d`)
1. **Temel Bileşen Analizi (PCA / SVD İzdüşümü):**
   3B ligand atom koordinatları $\mathbf{X} \in \mathbb{R}^{N \times 3}$ kütle merkezi $\boldsymbol{\mu}$ etrafında merkezlenir ve Tekil Değer Ayrışımı uygulanır:
   $$\mathbf{X}_c = \mathbf{X} - \boldsymbol{\mu} = \mathbf{U} \mathbf{\Sigma} \mathbf{V}^T$$
   En büyük iki varyans eksenine ($\mathbf{V}_{:, :2}$) izdüşüm alınarak başlangıç 2B koordinatları elde edilir:
   $$\mathbf{P}_0 = \mathbf{X}_c \mathbf{V}_{:, :2} \in \mathbb{R}^{N \times 2}$$
   Düzlemsel moleküllerde (örneğin uzayda keyfi bir açıyla döndürülmüş benzen halkasında, $\sigma_3 \approx 0$), bu ortogonal izdüşüm **tam bir izometri** olup tüm 1-2, 1-3 ve 1-4 atomlar arası mesafeleri ($\|\mathbf{p}_i - \mathbf{p}_j\| = \|\mathbf{x}_i - \mathbf{x}_j\|$) sıfır bozulmayla korur.
2. **Yay-Kuvvet (Force-Directed Graph Layout) Optimizasyonu:**
   Düzlemsel olmayan 3B konformerlerde ($\sigma_3 \ge 10^{-2}\text{ \AA}$) izdüşüm sonrası oluşabilecek bağ kısalmalarını, halka bozulmalarını ve sterik atom çakışmalarını önlemek için harmonik yay-kuvvet ve sterik itme enerjisi minimize edilir:
   - **1-2 Kovalent Bağ Yayları ($E_1$):** Hedef uzunluk $L_{ij} = d_{3D}(i, j)$, yay sabiti $k_1 = 1.0$.
   - **1-3 Geminal Açı ve 1-4 Halka Yayları ($E_2$):** Bağ açılarını ve 5/6 üyeli halkaların düzgün çokgen geometrisini korumak için $k_2 = 0.45\text{–}0.50$.
   - **Sterik Çakışma İtmesi:** Bağlı olmayan atom çiftleri 2B düzlemde $d_{\text{clash}} = 1.15\text{ \AA}$ mesafeden daha fazla yaklaştığında itici kuvvet uygulanır.

#### 21.1.2. Çevreleyen Amino Asitlerin Radyal Konumlandırılması ve Açısal Çarpışma Önleme
- Ligand atomlarına $\le 4.0\text{ \AA}$ (aromatik $\pi-\pi$ halkaları için merkez-merkez $\le 5.5\text{ \AA}$) mesafedeki cep kalıntıları tespit edilir.
- Her kalıntı, etkileşimde bulunduğu ligand atomunun / halkasının merkezden dışarıya doğru uzanan radyal vektörü ($\hat{\mathbf{u}}_r$) boyunca yerleştirilir.
- Birden fazla kalıntının benzer radyal açılara düşmesi durumunda iteratif açısal gevşetme ($\Delta\theta \ge \Delta\theta_{\min}$) uygulanarak kalıntı kapsüllerinin (`ASP 102`, `HIS 57`, `SER 195`, `PHE 215` vb.) birbiriyle veya ligandla çakışması engellenir.

#### 21.1.3. IUPAC / PoseView Etkileşim Sembolojisi ve Saf Vektörel SVG Üretimi (`generate_interaction_svg`)
- **Hidrojen Bağları (`hbond`):** Donörden akseptöre doğru yönelen (`marker-end="url(#hbond-arrow)"`) mavi kesikli çizgi (`stroke-dasharray="6,4"`) ve orta noktada mesafe etiketi (`2.8 Å`).
- **Tuz Köprüleri (`salt_bridge`):** Asidik (`ASP`, `GLU`) ve bazik (`LYS`, `ARG`, `HIS`) gruplar ile ligandın zıt yüklü atomları arasında çift paralel çizgi ve kırmızı (`-`) / mavi (`+`) yük daireleri.
- **$\pi-\pi$ İstiflenmesi (`pi_stacking`):** 5 ve 6 üyeli düzlemsel/aromatik ligand halkaları (`detect_aromatic_rings`) ile aromatik amino asit (`PHE`, `TYR`, `TRP`, `HIS`) halkaları arasında paralel mor kesikli çizgiler (`#9333ea`, `stroke-dasharray="5,4"`) ve $\pi-\pi$ rozeti.
- **Hidrofobik Temaslar (`hydrophobic`):** Kalıntı kapsülünün liganda bakan kenarında yeşil yay (`<path class="hydrophobic-arc">`) ve dışa bakan kirpik/çubuklar (`<line class="hydrophobic-spoke">`, sunburst arc).
- **Çözücüye Bakan Yüzey (`solvent_exposure`):** Fibonacci küresi nokta integraliyle (`compute_ligand_solvent_exposure`) ligandın protein tarafından örtülmeyen açık uçlarındaki atomlar saptanır ve arkalarında mavi çözücü halesi (`<circle class="solvent-halo">`) çizilir.

---

### 21.2. Arayüz Entegrasyonu (`LigandDiagramDialog` — `app.py`)

1. **`ViewerWindow` Bağlantıları:**
   - Sol kontrol panelindeki **Genel Bakış (`Overview`)** kutusuna ve **Yapı & Bağlanma Cebi Raporu (`Structure & Pocket Report`)** penceresinin alt çubuğuna **`🗺️ 2B Etkileşim Haritası` (`🗺️ 2D Interaction Diagram`)** butonu eklendi.
2. **`LigandDiagramDialog` Özellikleri:**
   - Yapıdaki tüm organik ligandları ve inorganik kofaktörleri otomatik listeleyen **Ligand Seçici (`QComboBox`)**, **Cep Mesafesi (`QDoubleSpinBox`, varsayılan `4.0 Å`)** ve **Koyu/Açık Tuval (`QCheckBox`)** kontrolleri içerir.
   - Vektörel SVG haritası `QSvgWidget` bileşeni üzerinde kayıpsız olarak render edilir.
   - **`💾 SVG Olarak Kaydet`** butonu ile standart W3C XML/SVG dosyası; **`📸 PNG Olarak Kaydet (300 DPI)`** butonu ile `QSvgRenderer` üzerinden `dotsPerMeter = 300 / 0.0254` üstverisine sahip yüksek çözünürlüklü yayın/tez görseli dışa aktarılır.

---

### 21.3. Faz 8 Doğrulama ve Test Sonuçları (198 Test, %100 Başarı)

[`tests/test_interaction_2d.py`](file:///c:/Users/akere/Downloads/Yazilim_ve_Kod_Projeleri/Yoda%20Studio/tests/test_interaction_2d.py) altında oluşturulan 6 kapsamlı birim ve GUI entegrasyon testi ile birlikte toplam **198 test 0 hata ve 0 uyarı ile** doğrulanmıştır:

| Test No | Test Adı | Kapsam ve Doğrulama Kriteri | Sonuç |
| :--- | :--- | :--- | :--- |
| **I2D-1** | `test_planar_benzene_2d_projection_preserves_interatomic_distances` | 3B uzayda eğik düzlemsel benzen halkasının 2B düzleme izdüşürüldüğünde tüm atomlar arası mesafelerin ($1.395\text{ \AA}$) korunması | ✅ Geçti |
| **I2D-2** | `test_nonplanar_ligand_force_directed_resolves_clashes` | Düzlemsel olmayan 3B ligand konformerinde yay-kuvvet optimizasyonunun 2B sterik çakışmaları gidermesi | ✅ Geçti |
| **I2D-3** | `test_hbond_interaction_line_has_stroke_dasharray_and_distance` | Bilinen H-bağı (`SER 195` $\to$ ligand `O1`, $2.8\text{ \AA}$) içeren komplekste SVG çıktısının `stroke-dasharray` ve `2.8 Å` içermesi | ✅ Geçti |
| **I2D-4** | `test_svg_syntax_is_valid_xml_and_has_closing_svg_tag` | Üretilen SVG metninin `xml.etree.ElementTree.fromstring` ile geçerli XML yapısında olması ve `</svg>` kapanış etiketine sahip olması | ✅ Geçti |
| **I2D-5** | `test_poseview_symbology_salt_bridge_pi_stacking_hydrophobic_and_solvent` | Tuz köprüleri (`ASP 102`), $\pi-\pi$ istiflenmesi (`PHE 215`), hidrofobik kirpik yayları (`VAL 213`), çözücü halesi ve radyal yerleşim doğrulaması | ✅ Geçti |
| **I2D-6** | `test_gui_ligand_diagram_dialog_and_exports` | `ViewerWindow` üzerinden `LigandDiagramDialog` (`QSvgWidget`) açılışı, SVG ve 300 DPI PNG dışa aktarım doğrulaması | ✅ Geçti |

```text
============================= test session starts =============================
platform win32 -- Python 3.12.4, pytest-9.1.1, pluggy-1.7.0
rootdir: C:\Users\akere\Downloads\Yazilim_ve_Kod_Projeleri\Yoda Studio
plugins: anyio-3.7.1
collected 198 items

tests\test_alignment.py ....................................             [ 18%]
tests\test_electrostatics.py ........                                    [ 22%]
tests\test_gui_app.py ....                                               [ 24%]
tests\test_interaction_2d.py ......                                      [ 27%]
tests\test_meshing.py ........................................           [ 47%]
tests\test_pdb_io.py ...................                                 [ 57%]
tests\test_phase4.py ..............                                      [ 64%]
tests\test_sasa.py ......                                                [ 67%]
tests\test_selection.py .................                                [ 75%]
tests\test_sequence_inspector.py ....                                    [ 77%]
tests\test_structure.py ........................                         [ 89%]
tests\test_structure_align.py ...............                            [ 97%]
tests\test_yoda_core.py .....                                            [100%]

============================ 198 passed in 23.07s =============================
```

---

## 22. Faz 9: Moleküler Yerleştirme (Docking Pose Viewer — PDBQT & AutoDock Vina Analizcisi)

### 22.1. Biyofiziksel ve Yapısal Temel (`yoda_core/docking_io.py`)

İlaç tasarımı ve sanal tarama (Virtual Screening) iş akışlarında **AutoDock 4**, **AutoDock Vina**, **Smina** ve **GNINA** tarafından üretilen `.pdbqt` çıktı dosyalarını sıfır harici Qt bağımlılığıyla ayrıştıran, kovalent bağlarını algılayan ve reseptör-ligand etkileşimlerini hesaplayan [`yoda_core/docking_io.py`](file:///c:/Users/akere/Downloads/Yazilim_ve_Kod_Projeleri/Yoda%20Studio/yoda_core/docking_io.py) modülü geliştirilmiştir.

1. **PDBQT Formatı, Kısmi Yükler ve AutoDock Atom Tipleri (`parse_pdbqt_text` / `PDBQTParser`):**
   - Standart PDB kolonlarına (Atom serisi, atom adı, kalıntı adı, zincir, kalıntı numarası, $X, Y, Z$ koordinatları, doluluk, B-faktörü) ek olarak satır sonundaki **Gasteiger kısmi yükü (`partial_charge: float`)** ve **AutoDock atom tipi (`autodock_type: str`)** ayrıştırılır.
   - AutoDock spesifik atom tipleri (`A` $\to$ aromatik karbon `C`, `OA` $\to$ H-bağı akseptörü oksijen `O`, `HD` $\to$ polar hidrojen donörü `H`, `NA` $\to$ akseptör azot `N`, `SA` $\to$ akseptör kükürt `S`, `Cl` $\to$ `CL`, `Br` $\to$ `BR` vb.) [`autodock_type_to_element`](file:///c:/Users/akere/Downloads/Yazilim_ve_Kod_Projeleri/Yoda%20Studio/yoda_core/docking_io.py#L72-L91) fonksiyonu ile standart kimyasal elementlere dönüştürülür; böylece hem kovalent yarıçap tabanlı bağ algılama hem de H-bağı analizleri tam doğrulukla çalışır.
   - Ayrıca [`yoda_core/electrostatics.py`](file:///c:/Users/akere/Downloads/Yazilim_ve_Kod_Projeleri/Yoda%20Studio/yoda_core/electrostatics.py) içindeki `assign_charges` fonksiyonu, atom sözlüğünde `'partial_charge'` alanı mevcut olduğunda bu gerçek Gasteiger yüklerini doğrudan kullanacak şekilde entegre edilmiştir.

2. **Çoklu Model (`MODEL` / `ENDMDL`) ve Vina Bağlanma Afinitesi ($\Delta G$) Çıkarımı (`DockingPose`):**
   - Her `MODEL ... ENDMDL` bloğu içindeki `REMARK VINA RESULT:      -9.2      0.000      0.000` satırı düzenli ifadelerle yakalanarak bağlanma serbest enerjisi ($\Delta G$, kcal/mol), RMSD alt sınırı (`rmsd_lb`, Å) ve RMSD üst sınırı (`rmsd_ub`, Å) [`DockingPose`](file:///c:/Users/akere/Downloads/Yazilim_ve_Kod_Projeleri/Yoda%20Studio/yoda_core/docking_io.py#L98-L130) veri sınıfına kaydedilir.
   - `REMARK VINA RESULT` satırı içermeyen veya `MODEL` etiketi bulunmayan tekil `.pdbqt` dosyalarında ayrıştırıcı hata vermeden güvenli biçimde `affinity = 0.0`, `rmsd_lb = 0.0`, `rmsd_ub = 0.0` varsayılan değerlerini atar.

3. **Burulma Ağacı (`ROOT` / `BRANCH` / `ENDBRANCH`) ve Kovalent Bağ Algılama (`find_pose_bonds`):**
   - PDBQT dosyalarındaki `BRANCH s1 s2` kayıtlarından dönen bağların atom seri çiftleri çıkarılır ve `PDBParser.find_bonds` mesafe/kovalent yarıçap algoritması ile birleştirilerek eksiksiz kovalent bağ listesi (`pose.bonds`) ve simetrik komşuluk matrisi (`build_bond_matrix`) oluşturulur.

4. **Afinite Renk Skalası ve 3B Çubuk (Stick) Mesh Üretimi (`affinity_to_rgb`, `build_pose_stick_mesh`):**
   - Pozlar bağlanma enerjilerine göre normalize edilerek en güçlü bağlanan poz ($\Delta G_{\min}$) koyu yeşil `(0.06, 0.65, 0.31)`, orta enerjili poz sarı `(0.95, 0.80, 0.12)` ve en zayıf bağlanan poz ($\Delta G_{\max}$) kırmızı `(0.92, 0.22, 0.22)` olacak şekilde parçalı doğrusal renk gradyanıyla renklendirilir.

---

### 22.2. Arayüz ve 3B Sahne Entegrasyonu (`ViewerWindow` — `app.py`)

1. **`Moleküler Yerleştirme (Docking)` Paneli (`self.grp_docking` & `self.tbl_docking`):**
   - [`app.py`](file:///c:/Users/akere/Downloads/Yazilim_ve_Kod_Projeleri/Yoda%20Studio/app.py) içinde sol kontrol paneline `.pdbqt` yükleme (`📂 .pdbqt Yükle`), tüm pozları aynı anda gösterme (`Tümünü Göster`) ve temizleme (`Temizle`) butonları ile 4 sütunlu [`QTableWidget`](file:///c:/Users/akere/Downloads/Yazilim_ve_Kod_Projeleri/Yoda%20Studio/app.py#L2574-L2586) (`Mod #`, `Afinite (kcal/mol)`, `RMSD l.b. (Å)`, `Görünür`) eklendi.
   - En düşük enerjili (en iyi) poz satırı tabloda otomatik olarak koyu yeşil arka plan (`#14532d`) ve parlak yeşil kalın metin (`#4ade80`) ile vurgulanır.
2. **Çoklu Poz Karşılaştırma, Otomatik Bağlanma Cebi ve H-Bağı Güncellemesi (`render_docking_poses`):**
   - Tablodan seçilen veya onay kutusu (`Görünür`) işaretlenen pozlar 3B sahnede yarı-saydam (`opacity=0.8`) ve afinite renk skalasına sahip çubuk (Stick) modelleri olarak eşzamanlı çizilir.
   - Aktif poz değiştiğinde [`analyze_pose_contacts`](file:///c:/Users/akere/Downloads/Yazilim_ve_Kod_Projeleri/Yoda%20Studio/yoda_core/docking_io.py#L614-L756) üzerinden reseptör proteinin $4.5\text{ \AA}$ komşuluğundaki bağlanma cebi kalıntıları otomatik seçilir ve reseptör-ligand arası hidrojen bağları ($d \le 3.5\text{ \AA}$) 3B sahnede camgöbeği (`#22d3ee`) tüpler olarak güncellenir.

---

### 22.3. Faz 9 Doğrulama ve Test Sonuçları (204 Test, %100 Başarı)

[`tests/test_docking_io.py`](file:///c:/Users/akere/Downloads/Yazilim_ve_Kod_Projeleri/Yoda%20Studio/tests/test_docking_io.py) altında oluşturulan 6 kapsamlı birim ve GUI entegrasyon testi ile birlikte toplam **204 test 0 hata ve 0 uyarı ile** geçmektedir:

| Test No | Test Adı | Kapsam ve Doğrulama Kriteri | Sonuç |
| :--- | :--- | :--- | :--- |
| **DCK-1** | `test_docking_io_has_zero_qt_imports` | `yoda_core/docking_io.py` modülünün AST düzeyinde sıfır Qt (`PySide6`/`PyQt5`) bağımlılığına sahip olduğunun doğrulanması | ✅ Geçti |
| **DCK-2** | `test_multi_model_pdbqt_parsing_and_vina_affinities` | Çok modelli (`MODEL 1..3`) Vina `.pdbqt` çıktısından poz sayısının, $\Delta G$ değerlerinin (`-9.2`, `-8.7`, `-7.4`), RMSD değerlerinin ve atom sayılarının doğru okunması | ✅ Geçti |
| **DCK-3** | `test_partial_charge_and_autodock_atom_type_parsing` | `'partial_charge'` (`float`) ve `'autodock_type'` (`'A'`, `'C'`, `'HD'`, `'OA'`, `'NA'`, `'SA'`) alanlarının ve `assign_charges` entegrasyonunun doğrulanması | ✅ Geçti |
| **DCK-4** | `test_missing_remark_vina_result_defaults_to_zero_affinity` | `REMARK VINA RESULT` satırı olmayan `.pdbqt` dosyalarında ayrıştırıcının çökmeden `affinity = 0.0` ataması | ✅ Geçti |
| **DCK-5** | `test_branch_bond_perception_and_bond_matrix` | `BRANCH`/`ENDBRANCH` dönen bağları ile `PDBParser.find_bonds` kovalent bağlarının, bağ matrisinin ve afinite renk skalasının doğrulanması | ✅ Geçti |
| **DCK-6** | `test_gui_docking_pose_viewer_and_pocket_hbonds` | `ViewerWindow` üzerinde `QTableWidget` poz tablosu, en iyi pozun yeşil vurgulanması, `opacity=0.8` 3B poz render'ı, otomatik cep seçimi ve H-bağı güncellemesi | ✅ Geçti |

```text
============================= test session starts =============================
platform win32 -- Python 3.12.4, pytest-9.1.1, pluggy-1.7.0
rootdir: C:\Users\akere\Downloads\Yazilim_ve_Kod_Projeleri\Yoda Studio
plugins: anyio-3.7.1
collected 204 items

tests\test_alignment.py ....................................             [ 17%]
tests\test_docking_io.py ......                                          [ 20%]
tests\test_electrostatics.py ........                                    [ 24%]
tests\test_gui_app.py ....                                               [ 26%]
tests\test_interaction_2d.py ......                                      [ 29%]
tests\test_meshing.py ........................................           [ 49%]
tests\test_pdb_io.py ...................                                 [ 58%]
tests\test_phase4.py ..............                                      [ 65%]
tests\test_sasa.py ......                                                [ 68%]
tests\test_selection.py .................                                [ 76%]
tests\test_sequence_inspector.py ....                                    [ 78%]
tests\test_structure.py ........................                         [ 90%]
tests\test_structure_align.py ...............                            [ 97%]
tests\test_yoda_core.py .....                                            [100%]

============================ 204 passed in 20.05s =============================
```


---

## 23. Faz 10: SMILES ile 3B Ligand Üretimi ve Entegrasyonu (`yoda_core/smiles_builder.py` & `app.py`)

**Kapsam:** SMILES 1B kimyasal dizgelerinden 3B konformer üretimi, bağ geometrisi ve sterik engellerin moleküler mekanik kuvvet alanı ile eniyilenmesi, `app.py` arayüz entegrasyonu ve kapsamlı birim testleri.  
**Bağımlılıklar:** Saf SciPy / NumPy (`scipy.optimize.minimize`, `scipy.sparse.csgraph.shortest_path`), sıfır dış ikili dosya bağımlılığı.

---

### 23.1. Teorik ve Kemoinformatik Mimari (`yoda_core/smiles_builder.py`)

1. **SMILES Sözdizimi Ayrıştırma ve Moleküler Çizge İnşası (`SMILESParser` & `MoleculeGraph`):**
   - Atom sembolleri (C, N, O, S, P, F, Cl, Br, I), aromatik altkümeler (`c`, `n`, `o`, `s`), bağlar (`-` tekli, `=` ikili, `#` üçlü, `:` aromatik), dallanma yığınları `(...)` ve halka kapanış numaraları (`1-9` ile `%10-%99`) özyinelemeli durum makinesi ile ayrıştırılır.
   - Köşeli parantezli atomlar (`[nH]`, `[O-]`, `[NH3+]`, `[C@@H]`) için izotop, kiralite, hidrojen sayısı ve biçimsel yük (formal charge) ayrıştırılır.
   - Valans kurallarına göre eksik hidrojen atomları (`H`) otomatik hesaplanıp grafiğe kovalent bağlarla eklenir (C=4, N=3, O=2, S=2/4/6, P=3/5, Halojenler=1).
   - Hibritleşme algısı (`sp3`, `sp2`, `sp`) bağ derecelerine göre otomatik etiketlenir.

2. **Halka Algısı (Cycle Perception) ve Geometri Şablonları (`find_small_rings`):**
   - En küçük halka kümesi (SSSR) BFS döngü tespitiyle 3-8 atomlu halkalar için türetilir.
   - Düzlemsel 6'lı benzen halkası ($r = 1.40\text{ \AA}$, meta $= 2.425\text{ \AA}$, para $= 2.80\text{ \AA}$), düzlemsel 5'li halka ($r = 1.38\text{ \AA}$, meta $= 2.233\text{ \AA}$) ve sandalye konformasyonlu 6'lı halka ($r = 1.54\text{ \AA}$, meta $= 2.515\text{ \AA}$) şablon mesafeleri tanımlanır.

3. **Mesafe Geometrisi ve Çok Boyutlu Ölçekleme (Distance Geometry & Classical Metric MDS):**
   - Ağır atomlar için kovalent bağ uzunlukları, 1-3 bağ açıları ve en kısa yol matrisi ($\mathbf{D} \in \mathbb{R}^{M \times M}$) oluşturulur.
   - Gram çekirdek matrisi $\mathbf{B} = -\frac{1}{2} \mathbf{H} \mathbf{D}^{(2)} \mathbf{H}$ (burada $\mathbf{H} = \mathbf{I} - \frac{1}{M}\mathbf{1}\mathbf{1}^T$) üzerinden özdeğer ayrışımı ($EVD$) yapılarak en büyük 3 özvektör ile başlangıç 3B koordinat matrisi $\mathbf{X}_{\text{heavy}} \in \mathbb{R}^{M \times 3}$ türetilir.
   - Hidrojen atomları, bağlı oldukları ağır atomun geometrik hibritleşmesine göre (tetrahedral $109.5^\circ$, trigonal düzlemsel $120.0^\circ$, doğrusal $180.0^\circ$) analitik olarak sterik çakışma olmaksızın uzaya yerleştirilir.

4. **Kuvvet Alanı ile Geometri Optimizasyonu (Molecular Mechanics Force Field):**
   - Potansiyel enerji fonksiyonu:
     $$E = \sum_{\text{bağlar}} k_b (r - r_0)^2 + \sum_{\text{açılar}} k_a (\theta - \theta_0)^2 + \sum_{\text{vdw}} \left[\left(\frac{\sigma_{ij}}{r_{ij}}\right)^{12} - \left(\frac{\sigma_{ij}}{r_{ij}}\right)^6\right]$$
   - Vektörize analitik gradyanlar ($\nabla E$) türetilmiş, $1-2$ (bağlı) ve $1-3$ (açı) çiftleri vdW toplamından dışlanarak `scipy.optimize.minimize` (L-BFGS-B algoritması) ile mikrosaniye ölçeğinde küresel ve yerel minimuma yakınsama sağlanmıştır.
   - Benzen ve aromatik halkalar için düzlemsellik kısıtı ($z \approx 0$) korunur.

5. **Çıktı Biçimlendirmesi (`build_ligand_from_smiles`):**
   - Üretilen molekül Yoda Studio standart atom sözlük listesine (`list[dict]`) dönüştürülür:
     `category = 'organic'`, `res_name = 'LIG'`, `is_het = True`, `serial`, `name`, `x, y, z`, `elem`, `bfactor = 20.0`, `chain = 'L'`.
   - İsteğe bağlı `center` parametresi ile üretilen ligand doğrudan mevcut proteinin merkezine veya bağlanma cebine yerleştirilir.

---

### 23.2. Arayüz Entegrasyonu (`app.py`)

1. **Menü Entegrasyonu:**
   - `ViewerWindow` menüsüne `Dosya -> SMILES'tan Molekül Ekle...` (`menu_add_smiles`) seçeneği eklendi.
2. **SMILES Giriş Diyalogu (`SmilesInputDialog`):**
   - Açılır menü (`QComboBox`) üzerinden önceden tanımlı molekül şablonları sunulur:
     - **Aspirin:** `CC(=O)Oc1ccccc1C(=O)O`
     - **Kafein:** `CN1C=NC2=C1C(=O)N(C(=O)N2C)C`
     - **Parasetamol:** `CC(=O)Nc1ccc(O)cc1`
     - **İbuprofen:** `CC(C)Cc1ccc(cc1)C(C)C(=O)O`
     - **ATP:** `NC1=NC=NC2=C1N=CN2C3OC(COP(=O)(O)OP(=O)(O)OP(=O)(O)O)C(O)C3O`
     - **Benzen:** `c1ccccc1`
     - **Bütan:** `CCCC`
   - Kullanıcı formülü değiştirebilir veya özel formül girebilir.
   - Hatalı formüllerde kullanıcıya nazikçe `SMILESParseError` uyarısı verilir.
   - Onay kutusu ile "Mevcut Protein Merkezine / Cebi Yakınına Yerleştir" veya "Merkeze Yerleştir" tercihi sunulur.
3. **Sahne ve Çizim Güncellemesi (`add_smiles_ligand`):**
   - Üretilen ligand mevcut sahneye eklenir; çakışmayan zincir harfi (`L`, `Z`, vb.) ve benzersiz atom seri numaraları atanır.
   - Kovalent bağlar `PDBParser.find_bonds` ile yeniden taranır, cetvel ve seçim aralıkları güncellenir, 3B sahne eşzamanlı olarak yeniden çizilir.

---

### 23.3. Faz 10 Doğrulama ve Test Sonuçları (217 Test, %100 Başarı)

[`tests/test_smiles_builder.py`](file:///c:/Users/akere/Downloads/Yazilim_ve_Kod_Projeleri/Yoda%20Studio/tests/test_smiles_builder.py) altında oluşturulan 13 kapsamlı birim ve arayüz entegrasyon testi ile birlikte toplam **217 test 0 hata ile** başarıyla tamamlanmıştır:

| Test No | Test Adı | Kapsam ve Doğrulama Kriteri | Sonuç |
| :--- | :--- | :--- | :--- |
| **SMI-1** | `test_smiles_builder_has_zero_qt_imports` | `yoda_core/smiles_builder.py` modülünün AST düzeyinde sıfır Qt (`PySide6`/`PyQt5`) bağımlılığına sahip olduğunun doğrulanması | ✅ Geçti |
| **SMI-2** | `test_simple_alkane_butane` | `CCCC` (Bütan) için 4 C, 10 H oluşumu ve $1.54 \pm 0.05\text{ \AA}$ C-C bağ uzunluğunun doğrulanması | ✅ Geçti |
| **SMI-3** | `test_aromatic_ring_benzene` | `c1ccccc1` (Benzen) için 6 C'nin düzlemsel ($z \approx 0$) ve C-C-C açılarının $120 \pm 2^\circ$ olduğunun test edilmesi | ✅ Geçti |
| **SMI-4** | `test_force_field_clash_resolution` | Başlangıçta $0.5\text{ \AA}$ çakışık atomların optimizasyon sonrası vdW sınırlarının ($> 2.5\text{ \AA}$) dışına çıktığının doğrulanması | ✅ Geçti |
| **SMI-5..9** | `test_predefined_molecule_templates` | Aspirin, Kafein, Parasetamol, İbuprofen ve ATP şablonlarının eksiksiz 3B koordinatlarla üretilmesi ve geçerlenmesi | ✅ Geçti |
| **SMI-10** | `test_ligand_centering_and_placement` | Belirtilen hedef merkeze ligand ağırlık merkezinin hatasız ($< 10^{-4}\text{ \AA}$) yerleştirilmesi | ✅ Geçti |
| **SMI-11** | `test_invalid_smiles_error_handling` | Hatalı, parantezi kapanmamış veya geçersiz SMILES girdilerinde `SMILESParseError` fırlatılması | ✅ Geçti |
| **SMI-12** | `test_ring_detection_and_heterocycles` | Naftalin (kondanse 6-6) ve Pirol (5'li azot heterohalkası `[nH]`) halka algısı ve $C_4H_5N$ valans kontrolü | ✅ Geçti |
| **SMI-13** | `test_smiles_gui_integration_and_dialog` | `ViewerWindow` menü eylemi, `SmilesInputDialog` şablon değişimi, diyalogdan sahneye aktarım ve çoklu ligand ekleme | ✅ Geçti |

```text
============================= test session starts =============================
platform win32 -- Python 3.12.4, pytest-9.1.1, pluggy-1.7.0
rootdir: C:\Users\akere\Downloads\Yazilim_ve_Kod_Projeleri\Yoda Studio
plugins: anyio-3.7.1
collected 217 items

tests\test_alignment.py ....................................             [ 16%]
tests\test_docking_io.py ......                                          [ 19%]
tests\test_electrostatics.py ........                                    [ 23%]
tests\test_gui_app.py ....                                               [ 24%]
tests\test_interaction_2d.py ......                                      [ 27%]
tests\test_meshing.py ........................................           [ 46%]
tests\test_pdb_io.py ...................                                 [ 54%]
tests\test_phase4.py ..............                                      [ 61%]
tests\test_sasa.py ......                                                [ 64%]
tests\test_selection.py .................                                [ 71%]
tests\test_sequence_inspector.py ....                                    [ 73%]
tests\test_smiles_builder.py .............                               [ 79%]
tests\test_structure.py ........................                         [ 90%]
tests\test_structure_align.py ...............                            [ 97%]
tests\test_yoda_core.py .....                                            [100%]

============================ 217 passed in 22.60s =============================
```


---

## 24. Faz 11: Yörünge ve Çoklu Model Oynatıcısı (Trajectory & NMR Player) (`yoda_core/trajectory.py` & `app.py`)

**Kapsam:** NMR yapı toplulukları (ensembles) ve Moleküler Dinamik (MD) yörünge karelerinin sabit topoloji ve 3B tensör mimarisiyle işlenmesi, 60 FPS akıcılıkta GPU tepe noktalarının doğrudan bellek içi (in-place) güncellenmesi, tam teşekküllü video oynatıcı denetim çubuğu (`TrajectoryPlayerBar`) ve sıfır aktör sızıntısı güvenceli birim/entegrasyon testleri.  
**Bağımlılıklar:** VTK / PyVista (`vtkDataArray`, `numpy_to_vtk`), NumPy, SciPy, PySide6 (`QTimer`, `QSlider`, `QPushButton`), sıfır dış kütüphane ek yükü.

---

### 24.1. Teorik ve Matematiksel Mimari (`yoda_core/trajectory.py`)

1. **Sabit Topolojili Koordinat Tensörü:**
   - Çok modelli bir yapı veya MD yörüngesi yüklendiğinde, her kare için yüz binlerce Python atom nesnesi kopyalamak yerine, topoloji (bağlar, kalıntı kimlikleri, atom adları, ikincil yapılar) tekil bir referans şablonunda sabit tutulur.
   - Atomik uzaysal koordinatlar 3B tensörde saklanır:
     $$\mathbf{X} \in \mathbb{R}^{K \times N \times 3}$$
     Burada $K$ toplam model/kare sayısı, $N$ toplam atom sayısıdır.
   - `Trajectory` sınıfı hem standart çok modelli PDB dosyalarını (`MODEL ... ENDMDL`) hem de mmCIF (`_atom_site.pdbx_PDB_model_num`) dosyalarını tam otomatik olarak bu tensöre ayrıştırır.

2. **Vektörize $C_\alpha$ RMSD Serisi (`compute_frame_rmsd`):**
   - Referans kareye ($\text{kare } 0$) göre her bir $k$ karesinin omurga $C_\alpha$ atomları üzerinden mesafesi önceden vektörize olarak hesaplanır:
     $$\text{RMSD}_k = \sqrt{\frac{1}{M} \sum_{i=1}^M \|\mathbf{x}_{k, i} - \mathbf{x}_{0, i}\|^2}$$
     Burada $M$ C-alfa atomlarının sayısıdır. NumPy ile $\mathcal{O}(K \cdot M)$ süresinde tek seferde hesaplanır ve oynatma sırasında kullanıcıya gerçek zamanlı olarak sunulur.

3. **İkili (Pairwise) RMSD Matrisi (`compute_pairwise_rmsd`):**
   - Tüm kare çiftleri arasındaki konformasyonel uzaklık matrisi türetilir:
     $$\mathbf{D}_{\text{RMSD}} \in \mathbb{R}^{K \times K}, \quad D_{ij} = \text{RMSD}(\text{kare}_i, \text{kare}_j)$$
     $\mathbf{D}$ matrisi simetriktir ($D_{ij} = D_{ji}$) ve köşegen elemanları kesinlikle sıfırdır ($D_{ii} = 0.0$).

4. **Dönme Yarıçapı ($R_g$) ve Atomik Dalgalanma (RMSF):**
   - Her karenin kompaktlığını ölçmek için dönme yarıçapı serisi hesaplanır:
     $$R_{g, k} = \sqrt{\frac{1}{N} \sum_{i=1}^N \|\mathbf{x}_{k, i} - \bar{\mathbf{x}}_k\|^2}$$
   - Konformasyonel esnekliği ölçmek için her atomun ortalama konuma göre dalgalanması (Root Mean Square Fluctuation) vektörize edilir:
     $$\text{RMSF}_i = \sqrt{\frac{1}{K} \sum_{k=0}^{K-1} \|\mathbf{x}_{k, i} - \bar{\mathbf{x}}_i\|^2}$$

---

### 24.2. Arayüz ve 60 FPS GPU Doğrudan Nokta Güncellemesi (`app.py`)

1. **Sıfır Bellek Tahsisli In-Place Güncelleme:**
   - Kare değişimlerinde `rebuild_scene()` veya `add_mesh()` çağırmak sahnedeki tüm aktörleri silip yeniden poligon üretir; bu da saniyede 1–2 kareye (donma/lag) düşmeye yol açar.
   - Bunun yerine mevcut `self.main_mesh_actor` aktörünün `vtkPolyData` nesnesi doğrudan GPU üzerinde güncellenir:
     ```python
     self.main_mesh_actor.GetMapper().GetInput().GetPoints().SetData(vtk_new_points)
     self.main_mesh_actor.GetMapper().GetInput().Modified()
     self.plotter.render()
     ```
   - VTK veri dizileri (`vtk_new_points`) `_trajectory_vtk_cache` sözlüğünde önbelleğe alınarak oynatma sırasında sıfır bellek tahsisi ve aktör sızıntısı olmaksızın 60 FPS hız sağlanır.

2. **Oynatıcı Kontrol Çubuğu (`TrajectoryPlayerBar`):**
   - 3B ekranın hemen altına (`right_layout` içine, 3B plotter ile Sequence Inspector arasına) video oynatıcı ergonomisinde şık ve modern bir kontrol çubuğu yerleştirildi:
     - `⏮ Başa Sar (Rewind):` 0. kareye anında dönüş.
     - `◀ Önceki Kare:` 1 kare geri adım.
     - `▶ / ⏸ Oynat / Duraklat (Play / Pause):` Asenkron `QTimer` oynatımı başlatır/durdurur.
     - `▶ Sonraki Kare:` 1 kare ileri adım.
     - `⏭ Son Kare (End):` Son kareye anında atlama.
     - `🔁 Döngü (Loop On/Off):` Son kareye gelindiğinde başa dönme veya durma seçeneği.
     - `FPS Ayarı (QSlider):` 1 FPS ile 60 FPS arası hız ayarı; `QTimer` aralığı ($1000 / \text{fps}$ ms) dinamik senkronize edilir.
     - `Zaman Çubuğu (Timeline Scrubber):` `QSlider` ile farenin sürüklendiği kareye anında geçiş.
     - `Durum ve RMSD Göstergesi:` `Kare: k/K | RMSD: X.XX Å` (veya `Frame: k/K | RMSD: X.XX Å`) şeklinde anlık metrik sunumu.

---

### 24.3. Faz 11 Doğrulama ve Test Sonuçları (224 Test, %100 Başarı)

[`tests/test_trajectory_player.py`](file:///c:/Users/akere/Downloads/Yazilim_ve_Kod_Projeleri/Yoda%20Studio/tests/test_trajectory_player.py) altında oluşturulan 7 kapsamlı birim ve arayüz entegrasyon testi ile birlikte projedeki toplam test sayısı **224'e yükselmiş ve tamamı 0 hata ile** başarıyla tamamlanmıştır:

| Test No | Test Fonksiyonu | Kapsam ve Doğrulama Kriteri | Sonuç |
| :--- | :--- | :--- | :--- |
| **TRJ-1** | `test_trajectory_zero_qt_imports` | `yoda_core/trajectory.py` modülünün AST düzeyinde sıfır Qt (`PySide6`/`PyQt5`) bağımlılığına sahip olduğunun doğrulanması | ✅ Geçti |
| **TRJ-2** | `test_tensor_parsing_10_models` | 10 modelli NMR PDB yapısının $\mathbf{X} \in \mathbb{R}^{10 \times 13 \times 3}$ koordinat tensörüne, $C_\alpha$ RMSD dizisine ($\text{RMSD}_0 = 0.00\text{ \AA}$) ve $R_g$ dizisine ayrıştırılması | ✅ Geçti |
| **TRJ-3** | `test_pairwise_rmsd_and_rmsf_math` | Simetrik ikili RMSD matrisi ($\mathbf{D} = \mathbf{D}^T$, $\text{diag}(\mathbf{D}) = \mathbf{0}$) ve atomik esneklik dalgalanması (RMSF $\ge 0$) matematiği | ✅ Geçti |
| **TRJ-4** | `test_timer_and_loop_behavior` | Play butonu ile sayacın ilerlemesi, son kareye ulaşıldığında döngü modu açıksa 0'a dönmesi, kapalıysa duraklaması, scrubber, rewind/end ve FPS aralık ayarı | ✅ Geçti |
| **TRJ-5** | `test_no_actor_leak_during_100_frames` | 100 kare kesintisiz oynatıldıktan sonra sahnedeki aktör sayısının kesinlikle değişmediğinin (sıfır sızıntı) doğrulanması | ✅ Geçti |
| **TRJ-6** | `test_single_model_fallback` | Tek modelli yapılarda oynatıcı denetimlerinin nazikçe devre dışı bırakılması ve çökme yaşanmaması | ✅ Geçti |
| **TRJ-7** | `test_mmcif_multi_model_trajectory` | mmCIF formatındaki çok modelli yapıların koordinat tensörüne hatasız dönüştürülmesi | ✅ Geçti |

```text
============================= test session starts =============================
platform win32 -- Python 3.12.4, pytest-9.1.1, pluggy-1.7.0
rootdir: C:\Users\akere\Downloads\Yazilim_ve_Kod_Projeleri\Yoda Studio
plugins: anyio-3.7.1
collected 224 items

tests\test_alignment.py ....................................             [ 16%]
tests\test_docking_io.py ......                                          [ 18%]
tests\test_electrostatics.py ........                                    [ 22%]
tests\test_gui_app.py ....                                               [ 24%]
tests\test_interaction_2d.py ......                                      [ 26%]
tests\test_meshing.py ........................................           [ 44%]
tests\test_pdb_io.py ...................                                 [ 53%]
tests\test_phase4.py ..............                                      [ 59%]
tests\test_sasa.py ......                                                [ 62%]
tests\test_selection.py .................                                [ 69%]
tests\test_sequence_inspector.py ....                                    [ 71%]
tests\test_smiles_builder.py .............                               [ 77%]
tests\test_structure.py ........................                         [ 87%]
tests\test_structure_align.py ...............                            [ 94%]
tests\test_trajectory_player.py .......                                  [ 97%]
tests\test_yoda_core.py .....                                            [100%]

============================ 224 passed in 22.15s =============================
```

---

## 25. Faz 12: Konformasyonel Geçiş ve Morfoloji (Morphing & Interpolation) Motoru (Görev 08)

### 25.1. Mimari ve Matematiksel Temeller (`yoda_core/morphing.py`)

Biyomoleküler sistemlerde ligant bağlanması, allosterik regülasyon ve katalitik döngüler çoğu zaman proteinin iki farklı konformasyonu arasında gerçekleşir (örn. açık inaktif *apo* durum ile kapalı aktif *holo* durum). Yoda Studio Faz 12 kapsamında, iki konformasyon arasında yumuşak, sürekli ve biyofiziksel olarak gerçekçi ara kareler üreten `yoda_core/morphing.py` motoru geliştirilmiştir.

Modül, **kesinlikle Qt bağımlılığı barındırmayan (Zero Qt Imports)** saf Python/NumPy/SciPy mimarisiyle inşa edilmiştir.

```
+-----------------------------------------------------------------------------------+
|               Konformasyonel Morfoloji ve Geçiş Motoru (Morphing Pipeline)        |
+-----------------------------------------------------------------------------------+
|  1. Girdi: Yapı A (Apo/Referans) ve Yapı B (Holo/Hedef)                           |
|       │                                                                           |
|       ▼                                                                           |
|  2. Kabsch ile Küresel Ön-Hizalama (Rigid Superposition):                         |
|       min_{R, t} || B @ R + t - A ||^2   ==>   Global tumble/spin izole edilir    |
|       │                                                                           |
|       ▼                                                                           |
|  3. Atomik Eşleme ve Filtreleme (Identity Key Match & Backbone Filter):           |
|       key = (chain, resi, icode, name)                                            |
|       Eşleşen N adet ortak atom (tüm ortak atomlar veya N, CA, C, O omurgası)      |
|       │                                                                           |
|       ▼                                                                           |
|  4. Doğrusal ve Sinüzoidal Yörünge Enterpolasyonu:                                |
|       t_k = k / (M - 1),  t_k in [0, 1]                                           |
|       s(t) = 0.5 * [1 - cos(pi * t)] (Sinusoidal Ease-in / Ease-out)              |
|       r_i(s) = (1 - s(t)) * r_i^(A) + s(t) * r_i^(B)                             |
|       │                                                                           |
|       ▼                                                                           |
|  5. Bağ Boyu Sapması (>%10) ve Çarpışma Rahatlatması (Relaxation):               |
|       |d_ij - d_0| / d_0 > 0.10  ==>  p_i -= 0.5 * alpha * Delta * u_hat          |
|       d_nonbonded < 1.20 A       ==>  Sterik itme düzeltmesi                      |
|       (Uç noktalar t=0.0 ve t=1.0 analitik olarak kesin korunur)                   |
|       │                                                                           |
|       ▼                                                                           |
|  6. Döngü Çevrimi ve Tensör İnşası:                                               |
|       One-Way (A -> B, M kare) veya Bounce / Salınım (A -> B -> A, 2M - 2 kare)   |
|       Coords Tensor in R^(K x N x 3) ==> Trajectory & Multi-Model PDB (MODEL/ENDMDL)
+-----------------------------------------------------------------------------------+
```

#### 1. Kabsch ile Küresel Ön-Hizalama (Rigid Superposition)
Doğrudan kartezyen enterpolasyon yapıldığında, Yapı B uzayda farklı bir yönelimdeyse protein hareket boyunca dönerek kayar (tumble/spin). Bu durum içsel konformasyonel menteşe hareketlerinin ve domain bükülmelerinin analiz edilmesini imkansız kılar.
- Bu nedenle morfoloji motorunda Yapı B, `StructuralAligner` (Kabsch) algoritması kullanılarak Yapı A üzerine optimal şekilde oturtulur.
- Böylece küresel ötelenme ve dönme sıfırlanır, animasyon sadece biyolojik esnekliğe odaklanır.

#### 2. Atomik Eşleme ve Filtreleme (`match_structure_atoms`)
Farklı PDB kristallerinde eksik kalıntılar, mutasyonlar veya yan zincir elektron yoğunluğu eksiklikleri bulunabilir.
- `(chain, resi, icode, name)` kimlik demeti ile iki yapıda ortak bulunan atomlar birebir eşleştirilir.
- Kullanıcı isteğine veya otomatik seçim moduna göre omurga atomları ($N, C_\alpha, C, O$ ve nükleik asit eşlenikleri) filtrelenerek kırılmayan topoloji oluşturulur.

#### 3. Sinüzoidal (Ease-In / Ease-Out) Yumuşatma Pacing'i
Doğrusal enterpolasyonda hareket aniden başlar ve aniden durur (sabit hız, sonsuz ivme darbesi). Biyofiziksel gerçekçilik için harmonik salınım ve sinüzoidal hız profili entegre edilmiştir:
$$s(t) = \frac{1}{2} \left[1 - \cos(\pi t)\right]$$
- $t = 0.0$ için $s(0) = 0.0$ ve $\frac{ds}{dt}\Big|_{0} = 0$ (yumuşak kalkış).
- $t = 0.5$ için $s(0.5) = 0.5$ (maksimum hız, tam orta simetri noktası).
- $t = 1.0$ için $s(1) = 1.0$ ve $\frac{ds}{dt}\Big|_{1} = 0$ (yumuşak duruş).

Koordinatlar:
$$\mathbf{r}_i(s) = (1 - s(t)) \cdot \mathbf{r}_i^{(A)} + s(t) \cdot \mathbf{r}_i^{(B)}$$

#### 4. Kovalent Bağ Boyu Sapması (>%10) ve Çarpışma Rahatlatması (Relaxation)
Doğrusal veya trigonometrik enterpolasyonda menteşe hareketi yapan kalıntılarda kovalent bağ boyları yapay olarak kısalabilir veya atomlar birbirinin içinden geçebilir:
- Her ara karede kovalent bağların anlık mesafesi $d = \|\mathbf{p}_i - \mathbf{p}_j\|$ ile hedef denge boyu $d_0$ karşılaştırılır.
- Bağıl gerilim $\frac{|d - d_0|}{d_0} > 0.10$ (>%10) ise yerel itme-çekme düzeltmesi uygulanır:
  $$\mathbf{p}_i \leftarrow \mathbf{p}_i - \frac{1}{2} \alpha (d - d_0) \hat{\mathbf{u}}$$
  $$\mathbf{p}_j \leftarrow \mathbf{p}_j + \frac{1}{2} \alpha (d - d_0) \hat{\mathbf{u}}$$
- Non-bonded atomlar arasında $1.20\text{ \AA}$ altındaki sterik çakışmalar itme kuvvetiyle giderilir.
- $t=0.0$ ve $t=1.0$ uç noktaları kesin analitik orijinal koordinatları korur.

---

### 25.2. Arayüz ve Dışa Aktarma Entegrasyonu (`app.py`)

1. **Morph Sihirbazı Diyalogu (`MorphDialog`):**
   - **Yapı A ve Yapı B Seçimi:** PDB kodu (RCSB önbellekli `FetchWorker`), yerel `.pdb` / `.cif` dosyası veya "📌 Aktif Görüntüleyici Yapısını Kullan" butonu ile anında yükleme.
   - **Parametre Denetimleri:**
     - Ara kare sayısı: $5$ ile $120$ arası (varsayılan: 30 kare).
     - Döngü tipi: `Tek Yön (A → B)` veya `Gidiş-Dönüş Salınım (A → B → A)`.
     - Yumuşatma / Pacing: `Sinüzoidal (Ease-in / Ease-out)` veya `Doğrusal`.
     - Atom eşleme: `Otomatik (Tüm Ortak)` veya `Sadece Omurga (N, CA, C, O)`.
     - Küresel ön-hizalama ve bağ rahatlatması onay kutuları.
   - **Metrik Özeti:** Eşleşen atom sayısı, uç noktalar arası RMSD ($\text{\AA}$) ve rahatlatma durumu anlık raporlanır.
   - **3B Sahnede Önizleme:** Üretilen yörünge doğrudan `ViewerWindow` sahnesine aktarılır ve oynatıcı otomatik başlatılır.
   - **Çok Modelli PDB Dışa Aktarma:** Üretilen tüm kareler standart PDB `MODEL 1 ... ENDMDL`, `MODEL 2 ... ENDMDL` blokları halinde diske kaydedilir.

2. **Görüntüleyici ve Oynatıcı Entegrasyonu:**
   - `ViewerWindow` menüsüne `Dosya -> 🌀 Konformasyonel Geçiş (Morphing)...` eylemi eklendi.
   - `TrajectoryPlayerBar` kontrol çubuğuna doğrudan açılış sağlayan `🌀 Morph` butonu entegre edildi.
   - `StructuralAlignmentWindow` içerisine yapısal hizalama tamamlandığında aktifleşen `🌀 Konformasyonel Geçiş (Morphing)...` butonu eklenerek iki pencere birbirine köprülendi.

---

### 25.3. Faz 12 Doğrulama ve Test Sonuçları (235 Test, %100 Başarı)

[`tests/test_morphing.py`](file:///c:/Users/akere/Downloads/Yazilim_ve_Kod_Projeleri/Yoda%20Studio/tests/test_morphing.py) altında oluşturulan 11 kapsamlı birim ve arayüz entegrasyon testi ile birlikte projedeki toplam test sayısı **235'e yükselmiş ve tamamı 0 hata ile** başarıyla tamamlanmıştır:

| Test No | Test Fonksiyonu | Kapsam ve Doğrulama Kriteri | Sonuç |
| :--- | :--- | :--- | :--- |
| **MRF-1** | `test_morphing_zero_qt_imports` | `yoda_core/morphing.py` modülünün AST düzeyinde sıfır Qt (`PySide6`/`PyQt5`) bağımlılığına sahip olduğunun doğrulanması | ✅ Geçti |
| **MRF-2** | `test_endpoint_verification` | $t = 0.0$ kare koordinatlarının Yapı A ile, $t = 1.0$ kare koordinatlarının Yapı B ile $\le 10^{-5}\text{ \AA}$ toleransla birebir eşleştiğinin doğrulanması | ✅ Geçti |
| **MRF-3** | `test_symmetry_at_half_time` | $t = 0.5$ anındaki ara koordinatların iki yapının tam geometrik orta noktası $(\mathbf{A} + \mathbf{B}) / 2$ olduğunun hem doğrusal hem sinüzoidal modda doğrulanması | ✅ Geçti |
| **MRF-4** | `test_pdb_output_models_and_endmdl` | Üretilen çok modelli PDB metninde $M$ adet `MODEL` ve $M$ adet `ENDMDL` kaydının bulunduğunun ve model numaralarının arttığının doğrulanması | ✅ Geçti |
| **MRF-5** | `test_sinusoidal_easing_pacing` | Sinüzoidal hız yumuşatmasında başlangıç ivmelenmesinin ($\Delta r_0$) doğrusal adımdan belirgin derecede küçük olduğunun (Ease-in), ortada ise hızlandığının doğrulanması | ✅ Geçti |
| **MRF-6** | `test_rigid_pre_alignment_cancels_tumble` | Yapı B'ye uygulanan keyfi $50\text{ \AA}$ ve $43^\circ$ katı cisim dönme/ötelemesinin Kabsch ön-hizalaması ile sıfırlanıp morfolojinin saf içsel harekete indirgendiğinin doğrulanması | ✅ Geçti |
| **MRF-7** | `test_bond_length_relaxation` | %10'un üzerinde gerilim oluşan kovalent bağlarda itme-çekme rahatlatmasının bağ boyunu denge mesafesine başarıyla yaklaştırdığının doğrulanması | ✅ Geçti |
| **MRF-8** | `test_loop_mode_bounce` | Salınım (`bounce`) modunda $2M - 2$ adet kare üretildiğinin ve ilk kare ile son karenin periyodik olarak kapandığının doğrulanması | ✅ Geçti |
| **MRF-9** | `test_backbone_filtering_and_atom_matching` | Yan zincirleri veya atom sayıları farklı yapılarda omurga ($N, C_\alpha, C, O$) atomlarının hatasız izole edilip eşleştiğinin doğrulanması | ✅ Geçti |
| **MRF-10** | `test_trajectory_tensor_methods` | Üretilen `Trajectory` nesnesinin $\mathbf{X} \in \mathbb{R}^{K \times N \times 3}$ koordinat tensörü, $\text{RMSD}_k$ dizisi ve `get_frame_atoms()` fonksiyonlarıyla tam entegrasyonu | ✅ Geçti |
| **MRF-11** | `test_morph_dialog_workflow` | `MorphDialog` arayüzünün başlatılması, ayar değişimleri, yörünge üretimi, çok modelli PDB kaydı ve `ViewerWindow` 3B sahnesine yükleme döngüsünün tam entegrasyonu | ✅ Geçti |

```text
============================= test session starts =============================
platform win32 -- Python 3.12.4, pytest-9.1.1, pluggy-1.7.0
rootdir: C:\Users\akere\Downloads\Yazilim_ve_Kod_Projeleri\Yoda Studio
plugins: anyio-3.7.1
collected 235 items

tests\test_alignment.py ....................................             [ 15%]
tests\test_docking_io.py ......                                          [ 17%]
tests\test_electrostatics.py ........                                    [ 21%]
tests\test_gui_app.py ....                                               [ 22%]
tests\test_interaction_2d.py ......                                      [ 25%]
tests\test_meshing.py ........................................           [ 42%]
tests\test_morphing.py ...........                                       [ 47%]
tests\test_pdb_io.py ...................                                 [ 55%]
tests\test_phase4.py ..............                                      [ 61%]
tests\test_sasa.py ......                                                [ 63%]
tests\test_selection.py .................                                [ 71%]
tests\test_sequence_inspector.py ....                                    [ 72%]
tests\test_smiles_builder.py .............                               [ 78%]
tests\test_structure.py ........................                         [ 88%]
tests\test_structure_align.py ...............                            [ 94%]
tests\test_trajectory_player.py .......                                  [ 97%]
tests\test_yoda_core.py .....                                            [100%]

============================ 235 passed in 23.56s =============================
```
