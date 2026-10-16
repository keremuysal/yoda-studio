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
