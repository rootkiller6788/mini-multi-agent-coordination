#include "../include/ta_core.h"
#include "../include/ta_assignment.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("Hungarian test\n"); fflush(stdout);
    
    TAAssignmentMatrix* cost = ta_matrix_create(3, 3, true);
    ta_matrix_set(cost, 0, 0, 4); ta_matrix_set(cost, 0, 1, 1); ta_matrix_set(cost, 0, 2, 3);
    ta_matrix_set(cost, 1, 0, 2); ta_matrix_set(cost, 1, 1, 0); ta_matrix_set(cost, 1, 2, 5);
    ta_matrix_set(cost, 2, 0, 3); ta_matrix_set(cost, 2, 1, 2); ta_matrix_set(cost, 2, 2, 2);
    
    printf("Matrix: %dx%d\n", cost->rows, cost->cols); fflush(stdout);
    
    TAHungarianState* hs = ta_hungarian_create(3, 3);
    printf("State created\n"); fflush(stdout);
    
    printf("row_match size ok, u=%.2f\n", hs->u[0]); fflush(stdout);
    
    int* assign = NULL;
    printf("Calling solve...\n"); fflush(stdout);
    int count = ta_hungarian_solve(hs, cost, &assign);
    printf("Count: %d\n", count); fflush(stdout);
    
    if (assign) {
        for (int i = 0; i < 3; i++) printf("  T%d->A%d\n", i, assign[i]);
        free(assign);
    }
    
    ta_hungarian_free(hs);
    ta_matrix_free(cost);
    printf("Done\n");
    return 0;
}
