// Sparse contractions for candidate searches only. No proof depends on this library.
extern "C" void fill(int n, const int* src, const int* dst, const double* val,
                     const double* c, double* out) {
    for (int i = 0; i < n; ++i)
        out[dst[i]] += val[i] * c[src[i]];
}

extern "C" void grad(int n, const int* src, const int* dst, const double* val,
                     const double* prod, double* out) {
    for (int i = 0; i < n; ++i)
        out[src[i]] += val[i] * prod[dst[i]];
}

extern "C" void products(int n, const int* row, const int* col, const double* a,
                         const double* b, double* out) {
    for (int i = 0; i < n; ++i)
        out[i] = a[row[i]] * b[col[i]];
}

extern "C" void step(int n, const double* val, const int* idx, const int* ptr,
                     const double* x, double* out) {
    for (int j = 0; j < n; ++j) {
        double a = 0, b = 0, c = 0, d = 0;
        int i = ptr[j], m = ptr[j + 1];
        for (; i + 3 < m; i += 4) {
            a += val[i] * x[idx[i]];
            b += val[i + 1] * x[idx[i + 1]];
            c += val[i + 2] * x[idx[i + 2]];
            d += val[i + 3] * x[idx[i + 3]];
        }
        for (; i < m; ++i)
            a += val[i] * x[idx[i]];
        out[j] = (a + b) + (c + d);
    }
}
