#include <stdio.h>
#include <math.h>

#define MAX 10
#define EPSILON 1e-7
#define MAX_ITER 1000

void inputMatrix(double mat[MAX][MAX], int n);
void gaussElimination(double mat[MAX][MAX], int n);
void gaussJordan(double mat[MAX][MAX], int n);
void gaussSeidel(double mat[MAX][MAX], int n);

int main() {
    int choice, n;
    double mat[MAX][MAX];

    printf("Masukkan ukuran matriks (n): ");
    scanf("%d", &n);
    if (n < 1 || n > MAX) {
        printf("Ukuran matriks harus antara 1 dan %d.\n", MAX);
        return 1;
    }

    do {
        printf("\nPilih Metode:\n");
        printf("1. Eliminasi Gauss\n");
        printf("2. Gauss-Jordan\n");
        printf("3. Gauss-Seidel\n");
        printf("4. Keluar\n");
        printf("Pilihan Anda: ");
        scanf("%d", &choice);

        switch (choice) {
            case 1:
                printf("\nInput matriks untuk Eliminasi Gauss:\n");
                inputMatrix(mat, n);
                gaussElimination(mat, n);
                break;
            case 2:
                printf("\nInput matriks untuk Gauss-Jordan:\n");
                inputMatrix(mat, n);
                gaussJordan(mat, n);
                break;
            case 3:
                printf("\nInput matriks untuk Gauss-Seidel:\n");
                inputMatrix(mat, n);
                gaussSeidel(mat, n);
                break;
            case 4:
                printf("Keluar program.\n");
                break;
            default:
                printf("Pilihan tidak valid!\n");
        }
    } while (choice != 4);

    return 0;
}

// Fungsi untuk memasukkan elemen matriks
void inputMatrix(double mat[MAX][MAX], int n) {
    printf("Masukkan elemen matriks augmented (%d x %d):\n", n, n + 1);
    for (int i = 0; i < n; i++) {
        for (int j = 0; j <= n; j++) {
            scanf("%lf", &mat[i][j]);
        }
    }
}

// Metode Eliminasi Gauss
void gaussElimination(double mat[MAX][MAX], int n) {
    for (int i = 0; i < n; i++) {
        // Partial pivoting: cari baris dengan nilai mutlak terbesar di kolom i
        int maxRow = i;
        for (int r = i + 1; r < n; r++) {
            if (fabs(mat[r][i]) > fabs(mat[maxRow][i]))
                maxRow = r;
        }
        if (fabs(mat[maxRow][i]) < 1e-12) {
            printf("Matriks singular, tidak ada solusi unik.\n");
            return;
        }
        if (maxRow != i) {
            for (int k = 0; k <= n; k++) {
                double tmp = mat[i][k];
                mat[i][k] = mat[maxRow][k];
                mat[maxRow][k] = tmp;
            }
        }
        // Eliminasi
        for (int j = i + 1; j < n; j++) {
            double ratio = mat[j][i] / mat[i][i];
            for (int k = 0; k <= n; k++) {
                mat[j][k] -= ratio * mat[i][k];
            }
        }
    }

    // Back Substitution
    double x[MAX];
    for (int i = n - 1; i >= 0; i--) {
        x[i] = mat[i][n];
        for (int j = i + 1; j < n; j++) {
            x[i] -= mat[i][j] * x[j];
        }
        x[i] /= mat[i][i];
    }

    printf("Hasil solusi:\n");
    for (int i = 0; i < n; i++) {
        printf("x%d = %.6f\n", i + 1, x[i]);
    }
}

// Metode Gauss-Jordan
void gaussJordan(double mat[MAX][MAX], int n) {
    for (int i = 0; i < n; i++) {
        // Partial pivoting: cari baris dengan nilai mutlak terbesar di kolom i
        int maxRow = i;
        for (int r = i + 1; r < n; r++) {
            if (fabs(mat[r][i]) > fabs(mat[maxRow][i]))
                maxRow = r;
        }
        if (fabs(mat[maxRow][i]) < 1e-12) {
            printf("Matriks singular, tidak ada solusi unik.\n");
            return;
        }
        if (maxRow != i) {
            for (int k = 0; k <= n; k++) {
                double tmp = mat[i][k];
                mat[i][k] = mat[maxRow][k];
                mat[maxRow][k] = tmp;
            }
        }
        // Normalisasi baris pivot
        double pivot = mat[i][i];
        for (int j = 0; j <= n; j++) {
            mat[i][j] /= pivot;
        }

        // Eleminasi baris lain
        for (int j = 0; j < n; j++) {
            if (j != i) {
                double ratio = mat[j][i];
                for (int k = 0; k <= n; k++) {
                    mat[j][k] -= ratio * mat[i][k];
                }
            }
        }
    }

    printf("Hasil solusi:\n");
    for (int i = 0; i < n; i++) {
        printf("x%d = %.6f\n", i + 1, mat[i][n]);
    }
}

// Metode Gauss-Seidel
void gaussSeidel(double mat[MAX][MAX], int n) {
    double x[MAX] = {0}, x_old[MAX];
    int iter = 0;
    double error;

    // Cek diagonal tidak boleh nol
    for (int i = 0; i < n; i++) {
        if (fabs(mat[i][i]) < 1e-12) {
            printf("Elemen diagonal nol, Gauss-Seidel tidak bisa dipakai.\n");
            return;
        }
    }

    printf("Iterasi solusi Gauss-Seidel:\n");
    do {
        error = 0;
        for (int i = 0; i < n; i++) {
            x_old[i] = x[i];
            double sum = mat[i][n];
            for (int j = 0; j < n; j++) {
                if (j != i) {
                    sum -= mat[i][j] * x[j];
                }
            }
            x[i] = sum / mat[i][i];
            error += fabs(x[i] - x_old[i]);
        }
        iter++;
        printf("Iterasi %d: ", iter);
        for (int i = 0; i < n; i++) {
            printf("x%d = %.6f ", i + 1, x[i]);
        }
        printf("\n");
    } while (error > EPSILON && isfinite(error) && iter < MAX_ITER);

    if (!isfinite(error) || error > EPSILON) {
        printf("Peringatan: tidak konvergen (divergen atau melebihi %d iterasi).\n", MAX_ITER);
        return;
    }

    printf("Solusi akhir:\n");
    for (int i = 0; i < n; i++) {
        printf("x%d = %.6f\n", i + 1, x[i]);
    }
}
