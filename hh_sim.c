/*
 * hh_sim.c
 * Project Akhir Metode Numerik - Simulasi Numerik Model Hodgkin-Huxley
 *
 * Bagian A : nilai tunak (n_inf, m_inf, h_inf) dan konstanta waktu
 *            (tau_n, tau_m, tau_h) untuk V = -100 ... 50 mV, langkah 0,5 mV
 * Bagian B : potensial istirahat V_rest sebagai akar F(V) = 0 (Eq 17)
 *            dengan metode biseksi dan Newton-Raphson
 * Bagian C : simulasi potensial aksi 0 <= t <= 30 ms dengan Euler dan RK4
 *            (dt = 0,01 ms), pulsa I_stim = 10 uA/cm^2 pada 5 <= t < 6 ms
 *
 * Bahasa   : C89 (ANSI C), hanya stdio.h, stdlib.h, math.h
 * Kompilasi: gcc -std=c89 -pedantic -Wall -Wextra -O2 -o hh_sim hh_sim.c -lm
 * Jalankan : ./hh_sim        (Windows: hh_sim.exe)
 *
 * Satuan   : waktu ms, tegangan mV, arus uA/cm^2,
 *            konduktansi mS/cm^2, kapasitansi uF/cm^2
 *
 * Berkas keluaran (CSV, dipisah koma):
 *   bagianA_gerbang.csv   V, n_inf, m_inf, h_inf, tau_n, tau_m, tau_h
 *   bagianB_biseksi.csv   iterasi biseksi
 *   bagianB_newton.csv    iterasi Newton-Raphson
 *   bagianB_hasil.csv     ringkasan V_rest dan kondisi awal
 *   bagianC_euler.csv     t, V, n, m, h, gNa, gK, I_stim (Euler)
 *   bagianC_rk4.csv       t, V, n, m, h, gNa, gK, I_stim (RK4)
 *   bagianC_rk4_tengah.csv RK4, stimulus dievaluasi di tengah langkah
 *   bagianC_ref.csv       RK4 dengan dt = 0,001 ms sebagai acuan galat
 *   bagianC_ringkasan.csv besaran penting tiap metode
 *   bagianC_konvergensi.csv galat maksimum terhadap dt
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>

/* ---------------- Parameter model (Tabel 2.2) ---------------- */
#define CM    1.0     /* uF/cm^2 */
#define GNA   120.0   /* mS/cm^2 */
#define GK    36.0    /* mS/cm^2 */
#define GL    0.3     /* mS/cm^2 */
#define ENA   50.0    /* mV */
#define EK    (-77.0) /* mV */
#define EL    (-54.4) /* mV */

/* ---------------- Pengaturan numerik ---------------- */
#define NVAR      4        /* y[0]=V, y[1]=n, y[2]=m, y[3]=h (urutan Eq 1-4) */
#define EPS_SING  1.0e-7   /* batas singularitas 0/0 pada alpha_n, alpha_m */
#define TOL_ROOT  1.0e-6   /* toleransi biseksi dan Newton (mV) */
#define MAXIT     200      /* batas iterasi pencarian akar */
#define H_DIFF    1.0e-4   /* langkah beda terpusat untuk F'(V) (mV) */

#define T_END     30.0     /* lama simulasi (ms) */
#define DT        0.01     /* langkah waktu Bagian C (ms) */
#define DT_REF    0.001    /* langkah waktu solusi acuan (ms) */
#define I_AMP     10.0     /* amplitudo pulsa (uA/cm^2) */
#define T_ON      5.0      /* awal pulsa (ms) */
#define T_OFF     6.0      /* akhir pulsa (ms), selang 5 <= t < 6 */

/* ---------------- Prototipe ---------------- */
double alpha_n(double V); double beta_n(double V);
double alpha_m(double V); double beta_m(double V);
double alpha_h(double V); double beta_h(double V);
double n_inf(double V); double m_inf(double V); double h_inf(double V);
double tau_n(double V); double tau_m(double V); double tau_h(double V);
double I_stim(double t);

void hh_rhs(double t, const double y[], double dydt[]);
void euler_step(double t, double y[], double dt);
void rk4_step(double t, double y[], double dt);

double F_rest(double V);
double dF_rest(double V);
double bisection(double a, double b, double tol, int maxit, int *iter);
double newton(double x0, double tol, int maxit, int *iter);

void bagian_A(void);
void bagian_B(double y0[]);
void simulasi(const char *nama_file, const char *metode, int pakai_rk4,
              int mode_stim, double dt, const double y0[], FILE *ringkasan,
              double *simpanV);
void uji_konvergensi(const double y0[]);

static FILE *buka(const char *nama)
{
    FILE *f = fopen(nama, "w");
    if (f == NULL) {
        fprintf(stderr, "Gagal membuka berkas %s\n", nama);
        exit(EXIT_FAILURE);
    }
    return f;
}

/* ================================================================
 * Laju transisi gerbang (Eq 5 - Eq 10)
 * alpha_n dan alpha_m berbentuk 0/0 di V = -55 dan V = -40 mV.
 * Singularitas ini dapat dihapus, limitnya dipakai jika |V+55| atau
 * |V+40| < 1e-7 (aturan L'Hopital: 0,01*10 = 0,1 dan 0,1*10 = 1).
 * ================================================================ */
double alpha_n(double V)
{
    double x = V + 55.0;
    if (fabs(x) < EPS_SING) return 0.1;
    return 0.01 * x / (1.0 - exp(-x / 10.0));
}
double beta_n(double V)  { return 0.125 * exp(-(V + 65.0) / 80.0); }

double alpha_m(double V)
{
    double x = V + 40.0;
    if (fabs(x) < EPS_SING) return 1.0;
    return 0.1 * x / (1.0 - exp(-x / 10.0));
}
double beta_m(double V)  { return 4.0 * exp(-(V + 65.0) / 18.0); }

double alpha_h(double V) { return 0.07 * exp(-(V + 65.0) / 20.0); }
double beta_h(double V)  { return 1.0 / (1.0 + exp(-(V + 35.0) / 10.0)); }

/* Nilai tunak dan konstanta waktu (Eq 11 - Eq 16) */
double n_inf(double V) { return alpha_n(V) / (alpha_n(V) + beta_n(V)); }
double m_inf(double V) { return alpha_m(V) / (alpha_m(V) + beta_m(V)); }
double h_inf(double V) { return alpha_h(V) / (alpha_h(V) + beta_h(V)); }
double tau_n(double V) { return 1.0 / (alpha_n(V) + beta_n(V)); }
double tau_m(double V) { return 1.0 / (alpha_m(V) + beta_m(V)); }
double tau_h(double V) { return 1.0 / (alpha_h(V) + beta_h(V)); }

/* Arus stimulus: 10 uA/cm^2 untuk 5 <= t < 6 ms, selain itu 0 */
/* Mode evaluasi stimulus di dalam satu langkah (lihat laporan, Bagian C):
 * 0 = standar, I_stim dievaluasi pada waktu tiap tahap (t, t+dt/2, t+dt)
 * 1 = I_stim dievaluasi sekali di tengah langkah, t_k + dt/2, sehingga
 *     pulsa diperlakukan konstan per langkah (batas pulsa jatuh tepat di grid) */
static int    stim_tengah = 0;
static double t_tengah    = 0.0;

double I_stim(double t)
{
    if (t >= T_ON && t < T_OFF) return I_AMP;
    return 0.0;
}

/* ================================================================
 * Ruas kanan sistem PDB (Eq 1 - Eq 4): dydt = f(t, y)
 * ================================================================ */
void hh_rhs(double t, const double y[], double dydt[])
{
    double V = y[0], n = y[1], m = y[2], h = y[3];
    double INa = GNA * m * m * m * h * (V - ENA);
    double IK  = GK * n * n * n * n * (V - EK);
    double IL  = GL * (V - EL);

    dydt[0] = (I_stim(stim_tengah ? t_tengah : t) - INa - IK - IL) / CM;
    dydt[1] = alpha_n(V) * (1.0 - n) - beta_n(V) * n;
    dydt[2] = alpha_m(V) * (1.0 - m) - beta_m(V) * m;
    dydt[3] = alpha_h(V) * (1.0 - h) - beta_h(V) * h;
}

/* Satu langkah Euler eksplisit: y(t+dt) = y(t) + dt f(t, y) */
void euler_step(double t, double y[], double dt)
{
    double k[NVAR];
    int i;
    t_tengah = t + 0.5 * dt;
    hh_rhs(t, y, k);
    for (i = 0; i < NVAR; i++) y[i] += dt * k[i];
}

/* Satu langkah Runge-Kutta orde 4 klasik */
void rk4_step(double t, double y[], double dt)
{
    double k1[NVAR], k2[NVAR], k3[NVAR], k4[NVAR], yt[NVAR];
    int i;

    t_tengah = t + 0.5 * dt;
    hh_rhs(t, y, k1);
    for (i = 0; i < NVAR; i++) yt[i] = y[i] + 0.5 * dt * k1[i];
    hh_rhs(t + 0.5 * dt, yt, k2);
    for (i = 0; i < NVAR; i++) yt[i] = y[i] + 0.5 * dt * k2[i];
    hh_rhs(t + 0.5 * dt, yt, k3);
    for (i = 0; i < NVAR; i++) yt[i] = y[i] + dt * k3[i];
    hh_rhs(t + dt, yt, k4);
    for (i = 0; i < NVAR; i++)
        y[i] += dt / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
}

/* ================================================================
 * Bagian B: F(V) (Eq 17) dan turunannya
 * ================================================================ */
double F_rest(double V)
{
    double m = m_inf(V), h = h_inf(V), n = n_inf(V);
    return -GNA * m * m * m * h * (V - ENA)
           - GK * n * n * n * n * (V - EK)
           - GL * (V - EL);
}

/* F'(V) dihampiri beda terpusat: [F(V+h) - F(V-h)] / (2h) */
double dF_rest(double V)
{
    return (F_rest(V + H_DIFF) - F_rest(V - H_DIFF)) / (2.0 * H_DIFF);
}

static FILE *log_bis = NULL;
static FILE *log_nr  = NULL;

/* Biseksi: berhenti bila setengah lebar selang < tol */
double bisection(double a, double b, double tol, int maxit, int *iter)
{
    double fa = F_rest(a), fb = F_rest(b), c = a, fc;
    int k;

    if (fa * fb > 0.0) {
        fprintf(stderr, "Biseksi: F(a) dan F(b) bertanda sama\n");
        *iter = 0;
        return a;
    }
    for (k = 1; k <= maxit; k++) {
        c = 0.5 * (a + b);
        fc = F_rest(c);
        if (log_bis != NULL)
            fprintf(log_bis, "%d,%.10f,%.10f,%.10f,%.6e,%.6e\n",
                    k, a, b, c, fc, 0.5 * (b - a));
        if (fc == 0.0 || 0.5 * (b - a) < tol) {
            *iter = k;
            return c;
        }
        if (fa * fc < 0.0) { b = c; fb = fc; }
        else               { a = c; fa = fc; }
    }
    *iter = maxit;
    return c;
}

/* Newton-Raphson: berhenti bila |x_{k+1} - x_k| < tol */
double newton(double x0, double tol, int maxit, int *iter)
{
    double x = x0, xb, f, df;
    int k;

    for (k = 1; k <= maxit; k++) {
        f = F_rest(x);
        df = dF_rest(x);
        if (df == 0.0) {
            fprintf(stderr, "Newton: turunan nol\n");
            break;
        }
        xb = x - f / df;
        if (log_nr != NULL)
            fprintf(log_nr, "%d,%.10f,%.6e,%.6e,%.10f,%.6e\n",
                    k, x, f, df, xb, fabs(xb - x));
        if (fabs(xb - x) < tol) {
            *iter = k;
            return xb;
        }
        x = xb;
    }
    *iter = maxit;
    return x;
}

/* ================================================================
 * Bagian A
 * ================================================================ */
void bagian_A(void)
{
    FILE *f = buka("bagianA_gerbang.csv");
    int k, jml_nan = 0;
    double V;

    fprintf(f, "V,n_inf,m_inf,h_inf,tau_n,tau_m,tau_h\n");
    /* 301 titik: V_k = -100 + 0,5 k, dihitung dari indeks (bukan akumulasi) */
    for (k = 0; k <= 300; k++) {
        V = -100.0 + 0.5 * k;
        fprintf(f, "%.1f,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f\n", V,
                n_inf(V), m_inf(V), h_inf(V), tau_n(V), tau_m(V), tau_h(V));
        if (n_inf(V) != n_inf(V) || m_inf(V) != m_inf(V)) jml_nan++;
    }
    fclose(f);

    printf("=== Bagian A ===\n");
    printf("Titik grid: 301, jumlah NaN: %d\n", jml_nan);
    printf("alpha_n(-55) = %.6f, alpha_m(-40) = %.6f\n",
           alpha_n(-55.0), alpha_m(-40.0));
    printf("Cek kontinuitas: alpha_n(-55+-1e-3) = %.6f / %.6f\n",
           alpha_n(-55.001), alpha_n(-54.999));
    printf("                 alpha_m(-40+-1e-3) = %.6f / %.6f\n",
           alpha_m(-40.001), alpha_m(-39.999));
}

/* Mencari nilai maksimum konstanta waktu pada grid Bagian A */
static void maks_tau(void)
{
    int k;
    double V, best[3] = {0.0, 0.0, 0.0}, Vb[3] = {0.0, 0.0, 0.0}, t[3];
    for (k = 0; k <= 300; k++) {
        V = -100.0 + 0.5 * k;
        t[0] = tau_n(V); t[1] = tau_m(V); t[2] = tau_h(V);
        if (t[0] > best[0]) { best[0] = t[0]; Vb[0] = V; }
        if (t[1] > best[1]) { best[1] = t[1]; Vb[1] = V; }
        if (t[2] > best[2]) { best[2] = t[2]; Vb[2] = V; }
    }
    printf("Maks tau_n = %.4f ms (V = %.1f), tau_m = %.4f ms (V = %.1f), "
           "tau_h = %.4f ms (V = %.1f)\n\n",
           best[0], Vb[0], best[1], Vb[1], best[2], Vb[2]);
}

/* ================================================================
 * Bagian B
 * ================================================================ */
void bagian_B(double y0[])
{
    int it_b = 0, it_n = 0;
    double Vb, Vn;
    FILE *f;

    log_bis = buka("bagianB_biseksi.csv");
    fprintf(log_bis, "k,a,b,c,F(c),setengah_lebar\n");
    Vb = bisection(-80.0, -50.0, TOL_ROOT, MAXIT, &it_b);
    fclose(log_bis); log_bis = NULL;

    log_nr = buka("bagianB_newton.csv");
    fprintf(log_nr, "k,x_k,F(x_k),dF(x_k),x_k+1,|x_k+1-x_k|\n");
    Vn = newton(-70.0, TOL_ROOT, MAXIT, &it_n);
    fclose(log_nr); log_nr = NULL;

    y0[0] = Vn;
    y0[1] = n_inf(Vn);
    y0[2] = m_inf(Vn);
    y0[3] = h_inf(Vn);

    printf("=== Bagian B ===\n");
    printf("F(-80) = %.6f, F(-50) = %.6f\n", F_rest(-80.0), F_rest(-50.0));
    printf("Biseksi : V_rest = %.8f mV, iterasi = %d, F = %.3e\n",
           Vb, it_b, F_rest(Vb));
    printf("Newton  : V_rest = %.8f mV, iterasi = %d, F = %.3e\n",
           Vn, it_n, F_rest(Vn));
    printf("Selisih : %.3e mV\n", fabs(Vb - Vn));
    printf("Kondisi awal: V0 = %.6f, n0 = %.6f, m0 = %.6f, h0 = %.6f\n\n",
           y0[0], y0[1], y0[2], y0[3]);

    f = buka("bagianB_hasil.csv");
    fprintf(f, "besaran,nilai\n");
    fprintf(f, "Vrest_biseksi,%.10f\niter_biseksi,%d\n", Vb, it_b);
    fprintf(f, "Vrest_newton,%.10f\niter_newton,%d\n", Vn, it_n);
    fprintf(f, "V0,%.10f\nn0,%.10f\nm0,%.10f\nh0,%.10f\n",
            y0[0], y0[1], y0[2], y0[3]);
    fclose(f);
}

/* ================================================================
 * Bagian C: integrasi waktu. t_k = k*dt (bukan t += dt)
 * ================================================================ */
#define NSIMPAN 3001   /* V tersimpan tiap 0,01 ms, t = 0 ... 30 ms */

void simulasi(const char *nama_file, const char *metode, int pakai_rk4,
              int mode_stim, double dt, const double y0[], FILE *ringkasan,
              double *simpanV)
{
    FILE *f = NULL;
    double y[NVAR], t, gna, gk;
    double Vmax = -1.0e9, tmax = 0.0, Vmin = 1.0e9, tmin = 0.0;
    double t_naik = -1.0;       /* waktu V pertama kali melewati 0 mV naik */
    double V_lama;
    long k, idx, nstep = (long)(T_END / dt + 0.5);
    int i, tulis_tiap = (int)(0.01 / dt + 0.5);   /* simpan tiap 0,01 ms */

    if (tulis_tiap < 1) tulis_tiap = 1;
    for (i = 0; i < NVAR; i++) y[i] = y0[i];
    stim_tengah = mode_stim;

    if (nama_file != NULL) {
        f = buka(nama_file);
        fprintf(f, "t,V,n,m,h,gNa,gK,Istim\n");
    }
    for (k = 0; k <= nstep; k++) {
        t = k * dt;
        gna = GNA * y[2] * y[2] * y[2] * y[3];
        gk  = GK * y[1] * y[1] * y[1] * y[1];
        if (simpanV != NULL) {             /* simpan V pada t kelipatan 0,01 ms */
            idx = (long)(t / 0.01 + 0.5);
            if (idx < NSIMPAN && fabs(idx * 0.01 - t) < 1.0e-9)
                simpanV[idx] = y[0];
        }
        if (f != NULL && k % tulis_tiap == 0)
            fprintf(f, "%.4f,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,%.1f\n",
                    t, y[0], y[1], y[2], y[3], gna, gk, I_stim(t));
        if (y[0] > Vmax) { Vmax = y[0]; tmax = t; }
        if (t > T_ON && y[0] < Vmin) { Vmin = y[0]; tmin = t; }
        if (k == nstep) break;

        V_lama = y[0];
        if (pakai_rk4) rk4_step(t, y, dt);
        else           euler_step(t, y, dt);
        if (t_naik < 0.0 && V_lama < 0.0 && y[0] >= 0.0)
            t_naik = t + dt * (0.0 - V_lama) / (y[0] - V_lama);
    }
    if (f != NULL) fclose(f);
    stim_tengah = 0;
    if (ringkasan == NULL) return;

    printf("%-9s dt=%.3f ms: Vmax = %.4f mV pada t = %.3f ms, "
           "Vmin = %.4f mV pada t = %.3f ms, t(V=0 naik) = %.4f ms, "
           "V(30) = %.4f mV\n",
           metode, dt, Vmax, tmax, Vmin, tmin, t_naik, y[0]);
    fprintf(ringkasan, "%s,%.4f,%.6f,%.3f,%.6f,%.3f,%.6f,%.6f\n",
                metode, dt, Vmax, tmax, Vmin, tmin, t_naik, y[0]);
}

/* Galat maksimum |V - V_acuan| pada t kelipatan 0,04 ms untuk beberapa dt */
void uji_konvergensi(const double y0[])
{
    static double Vref[NSIMPAN], Vuji[NSIMPAN];
    double dts[4] = {0.04, 0.02, 0.01, 0.005}, e, emax[3];
    int i, j, mtd;
    FILE *f = buka("bagianC_konvergensi.csv");

    simulasi(NULL, "acuan", 1, 1, 0.0005, y0, NULL, Vref);
    fprintf(f, "dt,galat_euler,galat_rk4,galat_rk4_tengah\n");
    printf("\nUji konvergensi (acuan RK4 dt = 0,0005 ms, stimulus tengah langkah)\n");
    printf("   dt      Euler        RK4          RK4-tengah\n");
    for (i = 0; i < 4; i++) {
        for (mtd = 0; mtd < 3; mtd++) {
            simulasi(NULL, "uji", mtd > 0, mtd == 2, dts[i], y0, NULL, Vuji);
            emax[mtd] = 0.0;
            for (j = 0; j < NSIMPAN; j += 4) {   /* t = 0,04 j/4 ms */
                e = fabs(Vuji[j] - Vref[j]);
                if (e > emax[mtd]) emax[mtd] = e;
            }
        }
        printf("  %.3f  %.4e  %.4e  %.4e\n", dts[i], emax[0], emax[1], emax[2]);
        fprintf(f, "%.4f,%.6e,%.6e,%.6e\n", dts[i], emax[0], emax[1], emax[2]);
    }
    fclose(f);
}

int main(void)
{
    double y0[NVAR];
    FILE *r;

    bagian_A();
    maks_tau();
    bagian_B(y0);

    printf("=== Bagian C ===\n");
    r = buka("bagianC_ringkasan.csv");
    fprintf(r, "metode,dt,Vmax,t_Vmax,Vmin,t_Vmin,t_V0_naik,V_30ms\n");
    /* hasil utama sesuai soal: I_stim(t) dievaluasi pada tiap tahap */
    simulasi("bagianC_euler.csv", "Euler", 0, 0, DT, y0, r, NULL);
    simulasi("bagianC_rk4.csv",   "RK4",   1, 0, DT, y0, r, NULL);
    /* pembanding: stimulus dievaluasi di tengah langkah */
    simulasi("bagianC_rk4_tengah.csv", "RK4-tgh", 1, 1, DT, y0, r, NULL);
    /* solusi acuan untuk menilai galat */
    simulasi("bagianC_ref.csv", "Acuan", 1, 1, DT_REF, y0, r, NULL);
    fclose(r);

    uji_konvergensi(y0);
    printf("\nSemua berkas CSV telah ditulis.\n");
    return 0;
}
