//fft.cpp
//implements the radix-2 Cooley-Tukey FFT (power-of-two lengths) and its inverse
//Bluestein's algorithm turns a transform of any length into radix-2 FFTs
#include "fft.h"
using namespace std;

//Cooley-Tukey fft
void FFT::fft(vector<complex<double>>& data, bool inverse) {
    int n = data.size();

    //number of bits in an index (n = 8 -> 3 bits)
    int bits = 0;
    while ((1 << bits) < n) {
        bits++;
    }
    //STEP 1: bit reversal (reorder the samples)
    for (int i = 0; i < n; i++) {
        int j = 0;
        int value = i;
        for (int b = 0; b < bits; b++) {
            j = (j << 1) | (value & 1);
            value = value >> 1;
        }
        if (i < j) {
            swap(data[i], data[j]);
        }
    }

    //STEP 2: butterflies (groups of 2, 4, 8 ... n)
    for (int size = 2; size <= n; size *= 2) {
        double angle = 2.0 * M_PI / size;
        if (!inverse) {
            angle = -angle;
        }
        complex<double> step(cos(angle), sin(angle));
        for (int start = 0; start < n; start += size) {
            complex<double> w(1.0, 0.0); //twiddle factor

            for (int k = 0; k < size / 2; k++) {
                complex<double> even = data[start + k];
                complex<double> odd = w * data[start + k + size / 2];

                data[start + k] = even + odd;
                data[start + k + size / 2] = even - odd;

                w *= step;
            }
        }
    }

    //inverse FFT is divided by n
    if (inverse) {
        for (int i = 0; i < n; i++) {
            data[i] /= n;
        }
    }
}



//fft for any length (Bluestein's algorithm)
void FFT::dft(vector<complex<double>>& data, bool inverse) {
    int n = data.size();

    //power of 2: use the normal FFT
    if ((n & (n - 1)) == 0) {
        fft(data, inverse);
        return;
    }

    //inverse: conjugate, forward DFT, conjugate again, divide by n
    if (inverse) {
        for (int i = 0; i < n; i++) {
            data[i] = conj(data[i]);
        }
        dft(data, false);
        for (int i = 0; i < n; i++) {
            data[i] = conj(data[i]) / static_cast<double>(n);
        }
        return;
    }

    //1. chirp
    vector<complex<double>> chirp(n);
    for (long long k = 0; k < n; k++) {
        double angle = M_PI * ((k * k) % (2LL * n)) / n;
        chirp[k] = complex<double>(cos(angle), -sin(angle));
    }

    //2. padded length (power of 2, at least 2n - 1)
    int m = 1;
    while (m < 2 * n - 1) {
        m *= 2;
    }

    //3. a = signal * chirp, b = conjugate chirp
    vector<complex<double>> a(m, 0.0);
    vector<complex<double>> b(m, 0.0);

    for (int k = 0; k < n; k++) {
        a[k] = data[k] * chirp[k];
    }
    b[0] = conj(chirp[0]);
    for (int k = 1; k < n; k++) {
        b[k] = conj(chirp[k]);
        b[m - k] = conj(chirp[k]);
    }

    //4. convolution with the FFT
    fft(a, false);
    fft(b, false);
    for (int k = 0; k < m; k++) {
        a[k] = a[k] * b[k];
    }
    fft(a, true);

    //5. multiply by the chirp again
    for (int k = 0; k < n; k++) {
        data[k] = a[k] * chirp[k];
    }
}