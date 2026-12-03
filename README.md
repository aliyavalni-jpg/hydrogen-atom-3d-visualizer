# Hydrogen Atom 3D Visualizer

Aplikasi edukasi untuk memvisualisasikan rapat probabilitas orbital atom hidrogen berdasarkan solusi analitik Persamaan Schrödinger bebas waktu dalam koordinat bola.

## 1. Persiapan
Pastikan Python 3.10 atau lebih baru sudah terpasang.

Buka terminal / Command Prompt di folder proyek, lalu buat lingkungan virtual (disarankan):

### Windows
```bash
py -m venv .venv
.venv\Scripts\activate
```

### macOS / Linux
```bash
python3 -m venv .venv
source .venv/bin/activate
```

## 2. Instal pustaka
```bash
python -m pip install -r requirements.txt
```

## 3. Jalankan aplikasi
```bash
streamlit run app.py
```
Browser biasanya akan terbuka otomatis pada alamat lokal yang ditampilkan di terminal (umumnya http://localhost:8501).

## 4. Isi aplikasi
- Pilih bilangan kuantum n, l, dan m.
- Lihat isosurface rapat probabilitas |psi|^2 dalam 3D.
- Lihat grafik distribusi probabilitas radial.
- Baca ringkasan teori dan batas model.

## Catatan ilmiah
- Model: atom hidrogen non-relativistik, tanpa spin, potensial Coulomb.
- Satuan jarak: Bohr radius (a0).
- Energi: eV, dengan E_n = -13.6057/n^2 eV.
- Plot 3D memperlihatkan rapat probabilitas, bukan lintasan elektron.
- Visualisasi memakai spherical harmonics kompleks. Untuk m bukan nol, rapat probabilitas |Y_l^m|^2 bersifat simetris azimut; ini bukan orbital real p_x/p_y atau kombinasi orbital real.
- Hasil visualisasi adalah representasi numerik pada grid terbatas, sehingga bentuk permukaan bergantung pada batas ruang dan resolusi grid.
