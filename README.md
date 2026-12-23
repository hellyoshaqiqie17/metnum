# Simulasi Numerik Model Hodgkin–Huxley

Project Akhir Mata Kuliah **(FTM25602016) Metode Numerik**  
Program Studi Teknik Robotika dan Kecerdasan Buatan  
Fakultas Teknologi Maju dan Multidisiplin — Universitas Airlangga (2026)

**Kelas:** RK-A1  
**Video Presentasi / Demo:** https://youtu.be/Ft_c3rJJzug  
**Repositori:** https://github.com/hellyoshaqiqie17/metnum

## Kelompok 6

| Nama | NIM |
| :--- | :--- |
| Hellyos Ageng Haqiqie | 163251001 |
| Arya Prasetya Wibawa | 163251023 |
| Hafid Musolih | 163251039 |

**Dosen Pengampu:**
- Ir. Asif Ali Zamzami, S.ST., M.Sc., Ph.D.
- Amila Sofiah, S.T., M.T.
- Ali Ikhsanul Qauli, S.Si., M.Eng., Ph.D.

---

## Deskripsi

Program `hh_sim.c` ditulis dalam standar **ANSI C (C89)** tanpa pustaka numerik eksternal (hanya menggunakan `stdio.h`, `stdlib.h`, dan `math.h`). Program menyelesaikan tiga bagian simulasi model *space-clamped* Hodgkin–Huxley secara berurutan:

1. **Bagian A:** Menghitung nilai *steady state* ($n_\infty, m_\infty, h_\infty$) dan konstanta waktu ($\tau_n, \tau_m, \tau_h$) pada $V = -100$ s.d. $50\ \text{mV}$ dengan langkah $0{,}5\ \text{mV}$ (301 titik), termasuk penanganan *removable singularity* $0/0$ di $V = -55\ \text{mV}$ dan $V = -40\ \text{mV}$.
2. **Bagian B:** Mencari potensial istirahat ($V_{\text{rest}}$) sebagai akar persamaan $F(V) = 0$ menggunakan metode **Bisection** pada selang $[-80, -50]\ \text{mV}$ dan metode **Newton–Raphson** dari $V_0 = -70\ \text{mV}$ (turunan beda terpusat, toleransi $10^{-6}\ \text{mV}$).
3. **Bagian C:** Menyimulasikan potensial aksi pada $0 \le t \le 30\ \text{ms}$ ($\Delta t = 0{,}01\ \text{ms}$) dengan pulsa $I_{\text{stim}} = 10\ \mu\text{A/cm}^2$ pada $5 \le t < 6\ \text{ms}$ menggunakan **Euler eksplisit** dan **Runge–Kutta orde 4 (RK4)**, beserta pembanding RK4 stimulus tengah langkah, solusi acuan ($\Delta t = 0{,}001\ \text{ms}$), dan uji konvergensi ($\Delta t = 0{,}04;\ 0{,}02;\ 0{,}01;\ 0{,}005\ \text{ms}$ terhadap acuan RK4 $\Delta t = 0{,}0005\ \text{ms}$).

---

## Struktur Berkas

```text
.
├── hh_sim.c      # Kode sumber utama (ANSI C / C89)
├── .gitignore    # Mengabaikan binary hasil kompilasi dan CSV hasil eksekusi
└── README.md     # Panduan kompilasi, eksekusi, dan deskripsi keluaran
```

---

## Prasyarat

- Kompiler C yang mendukung standar C89 (disarankan **GCC** di Linux/macOS atau **MinGW-w64** di Windows).
- Tidak memerlukan pustaka pihak ketiga; hanya menautkan pustaka matematika standar (`-lm`).

---

## Cara Kompilasi

Clone repositori terlebih dahulu (atau unduh berkas `hh_sim.c`):

```bash
git clone https://github.com/hellyoshaqiqie17/metnum.git
cd metnum
```

### Linux / macOS (GCC)

```bash
gcc -std=c89 -pedantic -Wall -Wextra -O2 -o hh_sim hh_sim.c -lm
```

### Windows (MinGW-w64 — PowerShell / Command Prompt)

```powershell
gcc -std=c89 -pedantic -Wall -Wextra -O2 -o hh_sim.exe hh_sim.c -lm
```

Penjelasan flag kompilasi:
- `-std=c89`: memastikan kode sesuai standar ANSI C (C89).
- `-pedantic -Wall -Wextra`: mengaktifkan pemeriksaan peringatan ketat.
- `-O2`: optimasi kecepatan eksekusi.
- `-o hh_sim` / `-o hh_sim.exe`: nama berkas eksekusi keluaran.
- `-lm`: menautkan pustaka matematika standar (`exp`, `fabs`, dll.).

> Catatan: Program juga dapat dikompilasi dengan Clang menggunakan flag yang sama (`clang -std=c89 -pedantic -Wall -Wextra -O2 -o hh_sim hh_sim.c -lm`).

---

## Cara Menjalankan

### Linux / macOS

```bash
./hh_sim
```

### Windows (PowerShell / Command Prompt)

```powershell
.\hh_sim.exe
```

Program berjalan kurang dari 1 detik, mencetak ringkasan hasil Bagian A, B, C, serta uji konvergensi ke konsol, dan menghasilkan **10 berkas CSV** di direktori kerja saat ini.

---

## Contoh Output Konsol

```text
=== Bagian A ===
Titik grid: 301, jumlah NaN: 0
alpha_n(-55) = 0.100000, alpha_m(-40) = 1.000000
Cek kontinuitas: alpha_n(-55+-1e-3) = 0.099995 / 0.100005
                 alpha_m(-40+-1e-3) = 0.999950 / 1.000050
Maks tau_n = 5.7923 ms (V = -77.0), tau_m = 0.5014 ms (V = -39.0), tau_h = 8.5817 ms (V = -67.0)

=== Bagian B ===
F(-80) = 7.717582, F(-50) = -61.740117
Biseksi : V_rest = -64.99972194 mV, iterasi = 25, F = -5.708e-07
Newton  : V_rest = -64.99972243 mV, iterasi = 6, F = 9.326e-15
Selisih : 4.894e-07 mV
Kondisi awal: V0 = -64.999722, n0 = 0.317681, m0 = 0.052934, h0 = 0.596111

=== Bagian C ===
Euler     dt=0.010 ms: Vmax = 39.3329 mV pada t = 7.530 ms, Vmin = -76.1857 mV pada t = 10.340 ms, t(V=0 naik) = 7.2979 ms, V(30) = -64.7927 mV
RK4       dt=0.010 ms: Vmax = 39.0684 mV pada t = 7.510 ms, Vmin = -76.1728 mV pada t = 10.340 ms, t(V=0 naik) = 7.2735 ms, V(30) = -64.7931 mV
RK4-tgh   dt=0.010 ms: Vmax = 39.0651 mV pada t = 7.510 ms, Vmin = -76.1728 mV pada t = 10.340 ms, t(V=0 naik) = 7.2752 ms, V(30) = -64.7928 mV
Acuan     dt=0.001 ms: Vmax = 39.0704 mV pada t = 7.514 ms, Vmin = -76.1728 mV pada t = 10.343 ms, t(V=0 naik) = 7.2752 ms, V(30) = -64.7928 mV

Uji konvergensi (acuan RK4 dt = 0,0005 ms, stimulus tengah langkah)
   dt      Euler        RK4          RK4-tengah
  0.040  2.5035e+01  1.9577e+00  4.2693e-02
  0.020  1.3187e+01  9.7932e-01  1.9474e-03
  0.010  6.7885e+00  4.8916e-01  1.0485e-04
  0.005  3.4088e+00  2.4441e-01  6.0685e-06

Semua berkas CSV telah ditulis.
```

---

## Daftar Berkas Keluaran CSV

| Nama Berkas | Header Kolom CSV | Keterangan |
| :--- | :--- | :--- |
| `bagianA_gerbang.csv` | `V, n_inf, m_inf, h_inf, tau_n, tau_m, tau_h` | Nilai *steady state* & konstanta waktu (301 titik, −100 s.d. 50 mV) |
| `bagianB_biseksi.csv` | `k, a, b, c, F(c), setengah_lebar` | Riwayat 25 iterasi metode *bisection* |
| `bagianB_newton.csv` | `k, x_k, F(x_k), dF(x_k), x_k+1, \|x_k+1-x_k\|` | Riwayat 6 iterasi metode Newton–Raphson |
| `bagianB_hasil.csv` | `besaran, nilai` | Ringkasan potensial istirahat dan kondisi awal simulasi |
| `bagianC_euler.csv` | `t, V, n, m, h, gNa, gK, Istim` | Simulasi potensial aksi Euler eksplisit ($\Delta t = 0{,}01\ \text{ms}$) |
| `bagianC_rk4.csv` | `t, V, n, m, h, gNa, gK, Istim` | Simulasi potensial aksi RK4 evaluasi stimulus per tahap ($\Delta t = 0{,}01\ \text{ms}$) |
| `bagianC_rk4_tengah.csv` | `t, V, n, m, h, gNa, gK, Istim` | Pembanding RK4 evaluasi stimulus di tengah langkah ($\Delta t = 0{,}01\ \text{ms}$) |
| `bagianC_ref.csv` | `t, V, n, m, h, gNa, gK, Istim` | Solusi acuan RK4 tengah langkah ($\Delta t = 0{,}001\ \text{ms}$) |
| `bagianC_ringkasan.csv` | `metode, dt, Vmax, t_Vmax, Vmin, t_Vmin, t_V0_naik, V_30ms` | Ringkasan besaran penting potensial aksi tiap metode |
| `bagianC_konvergensi.csv` | `dt, galat_euler, galat_rk4, galat_rk4_tengah` | Galat maksimum terhadap acuan RK4 ($\Delta t = 0{,}0005\ \text{ms}$) |

---

## Parameter Model (Satuan: ms, mV, µA/cm², mS/cm², µF/cm²)

| Parameter | Makro | Nilai | Satuan |
| :--- | :---: | :---: | :--- |
| Kapasitansi membran ($C_M$) | `CM` | `1.0` | µF/cm² |
| Konduktansi maks. $\text{Na}^+$ ($\bar{g}_{\text{Na}}$) | `GNA` | `120.0` | mS/cm² |
| Konduktansi maks. $\text{K}^+$ ($\bar{g}_{\text{K}}$) | `GK` | `36.0` | mS/cm² |
| Konduktansi bocor ($\bar{g}_{\text{L}}$) | `GL` | `0.3` | mS/cm² |
| Potensial balik $\text{Na}^+$ ($E_{\text{Na}}$) | `ENA` | `50.0` | mV |
| Potensial balik $\text{K}^+$ ($E_{\text{K}}$) | `EK` | `-77.0` | mV |
| Potensial balik bocor ($E_{\text{L}}$) | `EL` | `-54.4` | mV |
