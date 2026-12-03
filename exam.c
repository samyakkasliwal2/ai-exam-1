#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#define N 10
#define ITER 50
#define K 3
#define MAX 100

int img[MAX][MAX], hist[256], w, h;
double total, sum;

typedef struct {
    double x[K], v[K], pb[K];
    double fit, pfit;
} Particle;

void sort(double a[], double v[]) {
    int i, j;
    for (i = 0; i < K - 1; i++)
        for (j = i + 1; j < K; j++)
            if (a[i] > a[j]) {
                double t = a[i]; a[i] = a[j]; a[j] = t;
                t = v[i]; v[i] = v[j]; v[j] = t;
            }
}

double fitness(double t[]) {
    int i, c, count[4] = {0};
    double s[4] = {0}, mean, result = 0;

    for (i = 0; i < 256; i++) {
        c = (i > t[2]) ? 3 : (i > t[1]) ? 2 :
            (i > t[0]) ? 1 : 0;
        count[c] += hist[i];
        s[c] += i * hist[i];
    }

    for (c = 0; c < 4; c++) {
        if (count[c] == 0) return 0;
        mean = s[c] / count[c];
        result += count[c] * mean * mean;
    }
    return result / total - (sum / total) * (sum / total);
}

int main() {
    FILE *fp, *out;
    char type[3];
    int maxval, i, j, p, it, c;
    double gb[K], gf = -1;
    Particle a[N];

    printf("Enter PGM image filename: ");
    char name[100];
    scanf("%99s", name);

    fp = fopen(name, "r");
    if (!fp) return printf("File error\n"), 1;

    fscanf(fp, "%2s%d%d%d", type, &w, &h, &maxval);
    if (w > MAX || h > MAX || maxval != 255)
        return printf("Invalid PGM image\n"), 1;

    for (i = 0; i < h; i++)
        for (j = 0; j < w; j++) {
            fscanf(fp, "%d", &img[i][j]);
            hist[img[i][j]]++;
            total++;
            sum += img[i][j];
        }
    fclose(fp);

    srand(1);
    for (p = 0; p < N; p++) {
        for (j = 0; j < K; j++) {
            a[p].x[j] = rand() % 254 + 1;
            a[p].v[j] = 0;
        }
        sort(a[p].x, a[p].v);
        a[p].fit = fitness(a[p].x);
        a[p].pfit = a[p].fit;

        for (j = 0; j < K; j++)
            a[p].pb[j] = a[p].x[j];

        if (a[p].fit > gf) {
            gf = a[p].fit;
            for (j = 0; j < K; j++) gb[j] = a[p].x[j];
        }
    }

    for (it = 0; it < ITER; it++)
        for (p = 0; p < N; p++) {
            for (j = 0; j < K; j++) {
                a[p].v[j] = 0.7 * a[p].v[j]
                    + 1.5 * (rand() / (double)RAND_MAX)
                    * (a[p].pb[j] - a[p].x[j])
                    + 1.5 * (rand() / (double)RAND_MAX)
                    * (gb[j] - a[p].x[j]);

                a[p].x[j] += a[p].v[j];
                if (a[p].x[j] < 1) a[p].x[j] = 1;
                if (a[p].x[j] > 254) a[p].x[j] = 254;
            }

            sort(a[p].x, a[p].v);
            a[p].fit = fitness(a[p].x);

            if (a[p].fit > a[p].pfit) {
                a[p].pfit = a[p].fit;
                for (j = 0; j < K; j++)
                    a[p].pb[j] = a[p].x[j];
            }

            if (a[p].fit > gf) {
                gf = a[p].fit;
                for (j = 0; j < K; j++)
                    gb[j] = a[p].x[j];
            }
        }

    printf("Optimal thresholds: %.0f %.0f %.0f\n",
           gb[0], gb[1], gb[2]);

    out = fopen("segmented.pgm", "w");
    fprintf(out, "P2\n%d %d\n255\n", w, h);

    for (i = 0; i < h; i++) {
        for (j = 0; j < w; j++) {
            c = img[i][j] > gb[2] ? 255 :
                img[i][j] > gb[1] ? 170 :
                img[i][j] > gb[0] ? 85 : 0;
            fprintf(out, "%d ", c);
        }
        fprintf(out, "\n");
    }

    fclose(out);
    printf("Segmented image saved as segmented.pgm\n");
    return 0;
}
