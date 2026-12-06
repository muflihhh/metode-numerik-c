# Metode Numerik (C)

Kumpulan program tugas mata kuliah Metode Numerik, ditulis dalam bahasa C.
Dikerjakan sebagai tugas kuliah Informatika, UPN "Veteran" Jawa Timur.

## Isi

| File | Metode | Keterangan |
|------|--------|------------|
| `src/gauss.c` | Eliminasi Gauss, Gauss-Jordan, Gauss-Seidel | Program interaktif untuk menyelesaikan sistem persamaan linear (SPL) berukuran n x n (maks. 10) |
| `src/bisection.c` | Biseksi | Mencari akar f(x) = x² − 6x + 8 pada interval [3, 6], lengkap dengan tabel iterasi |
| `src/tabel.c` | Metode Tabel | Mencari akar f(x) = x² − 3x + 2 pada interval [−4, 2] dengan langkah h = 0,6 |

## Cara menjalankan

Butuh compiler C (misalnya GCC). Flag `-lm` diperlukan karena memakai `math.h`.

```bash
gcc src/gauss.c -o gauss -lm
./gauss

gcc src/bisection.c -o bisection -lm
./bisection

gcc src/tabel.c -o tabel -lm
./tabel
```

## Contoh penggunaan `gauss.c`

Input ukuran `n`, pilih metode, lalu masukkan matriks augmented (n x n+1).
Contoh untuk SPL

```
2y = 4
x + y = 3
```

Masukkan `n = 2`, lalu matriks:

```
0 2 4
1 1 3
```

Hasil: `x1 = 1`, `x2 = 2`.

## Catatan implementasi

- Eliminasi Gauss dan Gauss-Jordan memakai *partial pivoting*, sehingga tetap bekerja jika elemen diagonal bernilai nol. Matriks singular dideteksi dan ditolak.
- Gauss-Seidel memakai batas 1000 iterasi dan toleransi 1e-7. Metode ini hanya dijamin konvergen untuk matriks dominan diagonal. Jika tidak konvergen, program menampilkan peringatan.
- Fungsi f(x), interval, dan toleransi pada `bisection.c` dan `tabel.c` ditulis langsung di kode. Ubah di `f()` dan `main()` untuk fungsi lain.

## Batasan

Program ini dibuat untuk keperluan belajar, bukan untuk komputasi numerik skala besar.
