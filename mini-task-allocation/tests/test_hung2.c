#include "../include/ta_core.h"
#include "../include/ta_assignment.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <float.h>

int main(void) {
    /* Manual test of Hungarian: 2x2 */
    int n = 2, m = 2;
    
    /* Allocate state */
    TAHungarianState hs;
    hs.row_match = (int*)malloc(n * sizeof(int));
    hs.col_match = (int*)malloc(m * sizeof(int));
    hs.u = (double*)calloc(n, sizeof(double));
    hs.v = (double*)calloc(m, sizeof(double));
    hs.parent = (int*)malloc(m * sizeof(int));
    hs.way = (int*)malloc(m * sizeof(int));
    hs.minv = (double*)malloc(m * sizeof(double));
    hs.used = (bool*)malloc(m * sizeof(bool));
    
    /* Cost matrix */
    double cost_data[] = {4.0, 1.0, 2.0, 3.0}; /* 2x2 row-major */
    
    printf("n=%d m=%d\n", n, m);
    
    /* Initialize */
    for (int i = 0; i < n; i++) hs.u[i] = 0.0;
    for (int j = 0; j < m; j++) hs.v[j] = 0.0;
    for (int i = 0; i < n; i++) hs.row_match[i] = -1;
    for (int j = 0; j < m; j++) hs.col_match[j] = -1;
    
    printf("init done\n"); fflush(stdout);
    
    /* Hungarian: augment each row */
    for (int row = 0; row < n; row++) {
        printf("row=%d\n", row); fflush(stdout);
        hs.parent[0] = row;
        int j0 = 0;
        for (int j = 0; j < m; j++) {
            hs.minv[j] = DBL_MAX;
            hs.used[j] = false;
        }
        int cur_col = -1;
        
        do {
            printf("  j0=%d\n", j0); fflush(stdout);
            hs.used[j0] = true;
            int i0 = hs.parent[j0];
            printf("  i0=%d\n", i0); fflush(stdout);
            double delta = DBL_MAX;
            int j1 = 0;
            
            for (int j = 0; j < m; j++) {
                if (!hs.used[j]) {
                    double cur = cost_data[i0 * m + j] - hs.u[i0] - hs.v[j];
                    printf("    j=%d cur=%.2f\n", j, cur); fflush(stdout);
                    if (cur < hs.minv[j]) {
                        hs.minv[j] = cur;
                        hs.way[j] = j0;
                    }
                    if (hs.minv[j] < delta) {
                        delta = hs.minv[j];
                        j1 = j;
                    }
                }
            }
            
            printf("  delta=%.2f j1=%d\n", delta, j1); fflush(stdout);
            
            for (int j = 0; j < m; j++) {
                if (hs.used[j]) {
                    hs.u[hs.parent[j]] += delta;
                    hs.v[j] -= delta;
                } else {
                    hs.minv[j] -= delta;
                }
            }
            
            j0 = j1;
            cur_col = hs.col_match[j0];
            printf("  new j0=%d cur_col=%d\n", j0, cur_col); fflush(stdout);
            if (cur_col != -1) {
                hs.parent[j0] = cur_col;
            }
        } while (cur_col != -1);
        
        printf("  augmenting path...\n"); fflush(stdout);
        do {
            int j1 = hs.way[j0];
            printf("  j0=%d j1=%d\n", j0, j1); fflush(stdout);
            hs.parent[j0] = hs.parent[j1];
            hs.col_match[j0] = hs.parent[j0];
            if (hs.row_match[hs.parent[j0]] >= 0)
                hs.col_match[hs.row_match[hs.parent[j0]]] = -1;
            hs.row_match[hs.parent[j0]] = j0;
            j0 = j1;
        } while (j0 > 0);
    }
    
    printf("Result: ");
    for (int i = 0; i < n; i++) printf("T%d->A%d ", i, hs.row_match[i]);
    printf("\n");
    
    free(hs.row_match); free(hs.col_match); free(hs.u); free(hs.v);
    free(hs.parent); free(hs.way); free(hs.minv); free(hs.used);
    return 0;
}
