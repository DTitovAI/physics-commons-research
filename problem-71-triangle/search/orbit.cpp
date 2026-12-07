#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
using namespace std;
int main() {
  // U_i = [A_{0i},A_{1i},B_{i0},B_{i1}], c = C00 C01 C10 C11. integer packs
  // little endian (U0,U1,c)
  int ij[12][3] = {{-1, 0, 0}, {-1, 1, 0}, {0, -1, 0}, {1, -1, 0},
                   {-1, 0, 1}, {-1, 1, 1}, {0, -1, 1}, {1, -1, 1},
                   {0, 0, -1}, {0, 1, -1}, {1, 0, -1}, {1, 1, -1}};
  int g[48][12], ns = 0;
  int pi[] = {0, 1, 2};
  do {
    for (int m = 0; m < 8; m++) {
      for (int j = 0; j < 12; j++) {
        int k = 0;
        for (; k < 12; k++) {
          bool ok = true;
          for (int a = 0; a < 3; ++a) {
            int z = ij[j][a];
            if (z >= 0)
              z ^= m >> a & 1;
            if (z != ij[k][pi[a]])
              ok = false;
          }
          if (ok)
            break;
        }
        if (k == 12)
          abort();
        g[ns][j] = k;
      }
      ns++;
    }
  } while (next_permutation(pi, pi + 3));
  int n = 0;
  vector<int> idx(1 << 24, -1), reps, mult;
  for (int x = 0; x < (1 << 24); ++x)
    if (idx[x] == -1) {
      int s[] = {0, 1, 2, 3}, cnt = 0;
      for (int h = 0; h < 48; h++) {
        int a[4] = {};
        for (int i = 0; i < 12; i++)
          a[(x >> 2 * i) & 3] |= 1 << (2 * g[h][i]);
        do {
          int y = a[s[1]] + 2 * a[s[2]] + 3 * a[s[3]];
          if (idx[y] < 0)
            cnt++;
          idx[y] = n;
        } while (next_permutation(s, s + 4));
      }
      reps.push_back(x);
      mult.push_back(cnt);
      n++;
    }
  fprintf(stderr, "%d orbits\n", n);
  FILE *fp = fopen("orb", "wb");
  for (auto v : {&idx, &reps, &mult})
    fwrite(v->data(), 4, v->size(), fp);
  fclose(fp);
}
