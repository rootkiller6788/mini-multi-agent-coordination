/**
 * @file example_leader_follower.c
 * @brief Example: Leader-follower formation with 3 agents in V-formation.
 *
 * One leader moves along a sine-wave trajectory. Two followers maintain
 * predetermined offsets from the leader to form a V-shape.
 *
 * Demonstrates: leader-follower architecture, trajectory tracking,
 * distributed formation maintenance.
 *
 * Knowledge: L5 Leader-Follower Formation Control, L7 UAV Application
 * Reference: UAV swarm formation used by NASA, Tesla Autopilot platooning.
 */

#include <stdio.h>
#include <math.h>
#include "../include/formation_types.h"
#include "../include/formation_control.h"
#include "../include/consensus.h"

int main(void)
{
    int n_agents = 3;
    int dim = 2;
    double dt = 0.02;
    double t_max = 30.0;
    double K_p = 2.0;
    double K_d = 1.5;

    printf("=== Leader-Follower V-Formation ===\n\n");
    printf("Leader trajectory: sine wave\n");
    printf("Follower 1: offset (-1.0, -1.0) from leader\n");
    printf("Follower 2: offset (-1.0, +1.0) from leader\n\n");

    /* Initialize agents */
    AgentState agents[3];
    agent_state_init(&agents[0], 0, dim, 0.0, 0.0, 0.0, 1); /* Leader */
    agent_state_init(&agents[1], 1, dim, -1.0, -1.0, 0.0, 0); /* Follower 1 */
    agent_state_init(&agents[2], 2, dim, -1.0, 1.0, 0.0, 0);  /* Follower 2 */

    /* Leader-of matrix: leader_of[i][j] = 1 if i is leader of j */
    int leader_of[FORM_MAX_AGENTS][FORM_MAX_AGENTS];
    int i, j;
    for (i = 0; i < FORM_MAX_AGENTS; i++)
        for (j = 0; j < FORM_MAX_AGENTS; j++)
            leader_of[i][j] = 0;
    leader_of[0][1] = 1; /* Agent 0 is leader of agent 1 */
    leader_of[0][2] = 1; /* Agent 0 is leader of agent 2 */

    /* Offsets from leader to followers */
    double offsets[3][FORM_DIM_3D];
    offsets[1][0] = -1.0; offsets[1][1] = -1.0; /* Follower 1 offset */
    offsets[2][0] = -1.0; offsets[2][1] =  1.0; /* Follower 2 offset */
    offsets[0][0] = 0.0; offsets[0][1] = 0.0;   /* Leader (no offset) */

    printf("Simulating for t=%.0f s...\n", t_max);
    printf("%6s %12s %12s %12s %12s\n", "Time", "Ldr_X", "Ldr_Y", "F1_X", "F2_X");

    double t;
    for (t = 0.0; t <= t_max + dt; t += dt) {
        /* Update leader position: sine wave trajectory */
        double leader_vx = 0.5;
        double leader_vy = 0.3 * cos(0.2 * t);
        agents[0].velocity[0] = leader_vx;
        agents[0].velocity[1] = leader_vy;
        agents[0].control_input[0] = 0.0; /* Leader follows own path */
        agents[0].control_input[1] = 0.0;
        agent_state_integrate_euler(&agents[0], dt);

        /* Compute control for followers */
        double u[3][FORM_DIM_3D];
        formation_control_leader_follower(agents, n_agents, leader_of, offsets,
                                          K_p, K_d, u);
        int d;
        for (i = 1; i < n_agents; i++) {
            for (d = 0; d < dim; d++)
                agents[i].control_input[d] = u[i][d];
            agent_state_integrate_euler(&agents[i], dt);
        }

        /* Print every second */
        if (fmod(t, 1.0) < dt) {
            printf("%6.0f %12.4f %12.4f %12.4f %12.4f\n",
                   t, agents[0].position[0], agents[0].position[1],
                   agents[1].position[0], agents[2].position[0]);
        }
    }

    printf("\nFinal formation state:\n");
    for (i = 0; i < n_agents; i++) {
        printf("  Agent %d (%s): pos=(%.4f, %.4f), vel=(%.4f, %.4f)\n",
               i, agents[i].is_leader ? "Leader" : "Follower",
               agents[i].position[0], agents[i].position[1],
               agents[i].velocity[0], agents[i].velocity[1]);
    }

    /* Check formation maintenance: follower offsets should be maintained */
    double err1_x = agents[1].position[0] - (agents[0].position[0] - 1.0);
    double err1_y = agents[1].position[1] - (agents[0].position[1] - 1.0);
    double err2_x = agents[2].position[0] - (agents[0].position[0] - 1.0);
    double err2_y = agents[2].position[1] - (agents[0].position[1] + 1.0);
    double rms_err = sqrt((err1_x*err1_x + err1_y*err1_y +
                           err2_x*err2_x + err2_y*err2_y) / 4.0);
    printf("RMS formation tracking error: %.6f\n", rms_err);

    return (rms_err < 0.5) ? 0 : 1;
}
