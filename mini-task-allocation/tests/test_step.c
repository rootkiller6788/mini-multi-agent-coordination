#include "../include/ta_core.h"
#include "../include/ta_assignment.h"
#include "../include/ta_auction.h"
#include "../include/ta_consensus.h"
#include "../include/ta_optimization.h"
#include "../include/ta_utility.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("=== Step-by-step test ===\n");
    fflush(stdout);
    
    printf("1. task_create... "); fflush(stdout);
    TATask* t = ta_task_create(1, "T1", TA_TYPE_SINGLE_AGENT, TA_PRIORITY_NORMAL);
    printf("OK\n"); fflush(stdout);
    
    printf("2. agent_create... "); fflush(stdout);
    TAAgent* a = ta_agent_create(0, "A0", 0, 0, 1.0);
    printf("OK\n"); fflush(stdout);
    
    printf("3. capset... "); fflush(stdout);
    TACapabilitySet* cs = ta_capset_create();
    ta_capset_add(cs, "camera", 0.8);
    printf("OK\n"); fflush(stdout);
    
    printf("4. matrix_create... "); fflush(stdout);
    TAAssignmentMatrix* mat = ta_matrix_create(3, 3, true);
    printf("OK\n"); fflush(stdout);
    
    printf("5. hungarian_create... "); fflush(stdout);
    TAHungarianState* hs = ta_hungarian_create(3, 3);
    printf("OK\n"); fflush(stdout);
    
    printf("6. ta_matrix_set... "); fflush(stdout);
    ta_matrix_set(mat, 0, 0, 4); ta_matrix_set(mat, 0, 1, 1); ta_matrix_set(mat, 0, 2, 3);
    ta_matrix_set(mat, 1, 0, 2); ta_matrix_set(mat, 1, 1, 0); ta_matrix_set(mat, 1, 2, 5);
    ta_matrix_set(mat, 2, 0, 3); ta_matrix_set(mat, 2, 1, 2); ta_matrix_set(mat, 2, 2, 2);
    printf("OK\n"); fflush(stdout);
    
    printf("7. hungarian_solve... "); fflush(stdout);
    int* assign = NULL;
    int count = ta_hungarian_solve(hs, mat, &assign);
    printf("OK (count=%d)\n", count); fflush(stdout);
    if (assign) {
        for (int i = 0; i < 3; i++) printf("  T%d->A%d\n", i, assign[i]);
        free(assign);
    }
    
    printf("8. cleanup... "); fflush(stdout);
    ta_hungarian_free(hs);
    ta_matrix_free(mat);
    ta_capset_free(cs);
    ta_agent_free(a);
    ta_task_free(t);
    printf("OK\n"); fflush(stdout);
    
    printf("9. spatial_stats... "); fflush(stdout);
    TAPosition2D pts[4] = {{0,0}, {10,0}, {0,10}, {10,10}};
    TASpatialStats ss = ta_spatial_compute(pts, 4);
    printf("OK (mean=%.2f,%.2f)\n", ss.mean_x, ss.mean_y); fflush(stdout);
    
    printf("10. workload... "); fflush(stdout);
    TAAgent* ags[3];
    ags[0] = ta_agent_create(0, "A0", 0, 0, 1.0);
    ags[1] = ta_agent_create(1, "A1", 0, 0, 1.0);
    ags[2] = ta_agent_create(2, "A2", 0, 0, 1.0);
    const TAAgent* cags[3] = {ags[0], ags[1], ags[2]};
    TAWorkloadMetrics wm = ta_workload_compute(cags, 3);
    printf("OK (fairness=%.4f)\n", wm.fairness_index); fflush(stdout);
    free((void*)wm.agent_loads);
    ta_agent_free(ags[0]); ta_agent_free(ags[1]); ta_agent_free(ags[2]);
    
    printf("\nAll step tests passed!\n");
    return 0;
}
