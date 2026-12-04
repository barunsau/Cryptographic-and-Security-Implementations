#include <stdio.h>
#include <stdlib.h>
#include <complex.h>

#define PI 3.14159265358979323846

// Check whether n is a power of 2
int is_power_of_two(int n) {
    return n > 0 && (n & (n - 1)) == 0;
}


// 1. FFT: Coefficient Representation -> Point-Value Representation
void FFT(double complex *P, double complex *out, int n) {

    if (!is_power_of_two(n)) {
        fprintf(stderr, "Error: FFT size must be a positive power of 2\n");
        exit(EXIT_FAILURE);
    }

    if (n == 1) {
        out[0] = P[0];
        return;
    }

    // Split into even and odd coefficients
    double complex *Pe = malloc((n / 2) * sizeof(double complex));
    double complex *Po = malloc((n / 2) * sizeof(double complex));

    double complex *ye = malloc((n / 2) * sizeof(double complex));
    double complex *yo = malloc((n / 2) * sizeof(double complex));

    if (!Pe || !Po || !ye || !yo) {
        fprintf(stderr, "Memory allocation failed\n");
        exit(EXIT_FAILURE);
    }

    for (int i = 0; i < n / 2; i++) {
        Pe[i] = P[2 * i];
        Po[i] = P[2 * i + 1];
    }

    // Recursively compute FFT
    FFT(Pe, ye, n / 2);
    FFT(Po, yo, n / 2);

    // Butterfly operation
    double complex w_n = cexp(2.0 * PI * I / n);
    double complex w = 1.0;

    for (int j = 0; j < n / 2; j++) {
        double complex t = w * yo[j];

        out[j] = ye[j] + t;
        out[j + n / 2] = ye[j] - t;

        w *= w_n;
    }

    free(Pe);
    free(Po);
    free(ye);
    free(yo);
}

// 2. IFFT HELPER: Inverse FFT recursion
void IFFT_Helper(double complex *A, double complex *out, int n) {

    if (!is_power_of_two(n)) {
        fprintf(stderr, "Error: IFFT size must be a positive power of 2\n");
        exit(EXIT_FAILURE);
    }

    if (n == 1) {
        out[0] = A[0];
        return;
    }

    double complex *Ae = malloc((n / 2) * sizeof(double complex));
    double complex *Ao = malloc((n / 2) * sizeof(double complex));

    double complex *ye = malloc((n / 2) * sizeof(double complex));
    double complex *yo = malloc((n / 2) * sizeof(double complex));

    if (!Ae || !Ao || !ye || !yo) {
        fprintf(stderr, "Memory allocation failed\n");
        exit(EXIT_FAILURE);
    }

    for (int i = 0; i < n / 2; i++) {
        Ae[i] = A[2 * i];
        Ao[i] = A[2 * i + 1];
    }

    // Recursively compute IFFT
    IFFT_Helper(Ae, ye, n / 2);
    IFFT_Helper(Ao, yo, n / 2);

    // Inverse butterfly operation
    double complex w_n = cexp(-2.0 * PI * I / n);
    double complex w = 1.0;

    for (int j = 0; j < n / 2; j++) {
        double complex t = w * yo[j];

        out[j] = ye[j] + t;
        out[j + n / 2] = ye[j] - t;

        w *= w_n;
    }

    free(Ae);
    free(Ao);
    free(ye);
    free(yo);
}

// 3. IFFT: Point-Value Representation -> Coefficient Representation
void IFFT(double complex *Pvals, double complex *out, int n) {

    IFFT_Helper(Pvals, out, n);

    // Normalize by dividing each element by n
    for (int i = 0; i < n; i++) {
        out[i] /= n;
    }
}

// Find the smallest power of 2 >= x
int next_pow2(int x) {
    int n = 1;

    while (n < x) {
        if (n > 1073741823) {
            fprintf(stderr, "Error: Input size is too large\n");
            exit(EXIT_FAILURE);
        }
        n <<= 1;
    }

    return n;
}

// 4. Polynomial Multiplication using FFT
void multiply_polynomials(double *A, int sizeA,
                          double *B, int sizeB, double *result) {

    if (sizeA <= 0 || sizeB <= 0) {
        fprintf(stderr, "Error: Polynomial sizes must be positive\n");
        exit(EXIT_FAILURE);
    }

    int resultSize = sizeA + sizeB - 1;
    int n = next_pow2(resultSize);

    double complex *fa = calloc(n, sizeof(double complex));
    double complex *fb = calloc(n, sizeof(double complex));

    double complex *Fa = malloc(n * sizeof(double complex));
    double complex *Fb = malloc(n * sizeof(double complex));
    double complex *Fc = malloc(n * sizeof(double complex));
    double complex *fc = malloc(n * sizeof(double complex));

    if (!fa || !fb || !Fa || !Fb || !Fc || !fc) {
        fprintf(stderr, "Memory allocation failed\n");
        exit(EXIT_FAILURE);
    }

    // Copy polynomial coefficients into zero-padded arrays
    for (int i = 0; i < sizeA; i++)
        fa[i] = A[i];

    for (int i = 0; i < sizeB; i++)
        fb[i] = B[i];

    // Step 1: Apply FFT
    FFT(fa, Fa, n);
    FFT(fb, Fb, n);

    // Step 2: Pointwise multiplication
    for (int i = 0; i < n; i++) {
        Fc[i] = Fa[i] * Fb[i];
    }

    // Step 3: Apply IFFT
    IFFT(Fc, fc, n);

    // Extract real parts
    for (int i = 0; i < resultSize; i++) {
        result[i] = creal(fc[i]);
    }

    free(fa);
    free(fb);
    free(Fa);
    free(Fb);
    free(Fc);
    free(fc);
}

int main(void) {

    double A[] = {2, 3, 1};  // A(x) = 2 + 3x + x^2
    double B[] = {1, 0, 2};  // B(x) = 1 + 2x^2

    int sizeA = 3;
    int sizeB = 3;

    int resultSize = sizeA + sizeB - 1;

    double *C = malloc(resultSize * sizeof(double));

    if (C == NULL) {
        fprintf(stderr, "Memory allocation failed\n");
        return EXIT_FAILURE;
    }

    multiply_polynomials(A, sizeA, B, sizeB, C);

    printf("A(x) coefficients: ");
    for (int i = 0; i < sizeA; i++)
        printf("%g ", A[i]);

    printf("\nB(x) coefficients: ");
    for (int i = 0; i < sizeB; i++)
        printf("%g ", B[i]);

    printf("\nC(x) = A(x) * B(x) coefficients: ");
    for (int i = 0; i < resultSize; i++)
        printf("%.6f ", C[i]);

    printf("\nExpected: 2 3 5 6 2\n");

    free(C);

    return 0;
}
//source AI
