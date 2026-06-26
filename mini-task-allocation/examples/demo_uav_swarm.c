#include "../include/ta_core.h"
#include "../include/ta_assignment.h"
#include "../include/ta_consensus.h"
#include "../include/ta_utility.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("=== UAV Swarm Search-and-Rescue Task Allocation ===\n\n");
    int n_agents = 5, n_tasks = 8;
    TAAgent* agents[5];
    const char* anames[] = {"UAV-Alpha","UAV-Bravo","UAV-Charlie","UAV-Delta","UAV-Echo"};
    double ax[]={0,15,30,0,20}, ay[]={0,5,0,25,15};
    for(int a=0;a<n_agents;a++){
        agents[a]=ta_agent_create(a,anames[a],ax[a],ay[a],2.0+0.5*a);
        ta_agent_set_energy(agents[a],500.0,0.5);
        ta_agent_add_capability(agents[a],"camera",0.6+0.1*a);
        ta_agent_add_capability(agents[a],"lift",a>=3?0.8:0.3);
        ta_agent_add_capability(agents[a],"mobility",1.0);
    }
    TATask* tasks[8];
    const char* tnames[]={"Search Zone A","Search Zone B","Search Zone C","Rescue-1","Rescue-2","Supply Drop","Damage Assess","Comms Relay"};
    double tx[]={10,25,40,5,35,20,15,45}, ty[]={10,5,20,15,30,20,0,10};
    double rewards[]={30,25,20,100,90,40,35,25};
    TAPriority tpri[]={TA_PRIORITY_NORMAL,TA_PRIORITY_NORMAL,TA_PRIORITY_LOW,TA_PRIORITY_CRITICAL,TA_PRIORITY_EMERGENCY,TA_PRIORITY_HIGH,TA_PRIORITY_HIGH,TA_PRIORITY_NORMAL};
    for(int t=0;t<n_tasks;t++){
        tasks[t]=ta_task_create(t,tnames[t],TA_TYPE_SINGLE_AGENT,tpri[t]);
        ta_task_set_location(tasks[t],tx[t],ty[t]);
        ta_task_set_reward(tasks[t],rewards[t],0.0);
        ta_task_set_duration(tasks[t],2.0+t%3);
        ta_task_set_deadline(tasks[t],200.0);
        ta_task_add_requirement(tasks[t],"mobility",0.5);
    }
    ta_task_add_requirement(tasks[3],"lift",0.6);
    ta_task_add_requirement(tasks[4],"lift",0.7);
    ta_task_add_requirement(tasks[5],"lift",0.5);
    printf("--- Strategy: Greedy ---\n");
    TAAssignmentMatrix* mat=ta_matrix_create(n_tasks,n_agents,false);
    ta_matrix_fill_utility(mat,tasks,n_tasks,agents,n_agents,0.0);
    int* assign=NULL;
    int n_assign=ta_greedy_assign(mat,&assign);
    printf("Assigned %d/%d tasks\n",n_assign,n_tasks);
    double greedy_util=0;
    for(int t=0;t<n_tasks;t++) if(assign[t]>=0) greedy_util+=ta_task_utility(agents[assign[t]],tasks[t],0.0);
    printf("Greedy total utility: %.2f\n\n",greedy_util);
    ta_matrix_free(mat); free(assign);
    printf("--- Strategy: Optimal ---\n");
    TASystemConfig cfg=ta_config_default();
    cfg.n_tasks=n_tasks; cfg.n_agents=n_agents; cfg.default_strategy=TA_STRATEGY_OPTIMAL;
    TAAllocationResult* res=ta_result_create();
    ta_allocate_execute(res,tasks,n_tasks,agents,n_agents,&cfg);
    printf("Assigned %d/%d tasks, total utility: %.2f\n\n",res->n_assignments,n_tasks,res->total_utility);
    ta_result_free(res);
    printf("--- Strategy: CBBA ---\n");
    for(int t=0;t<n_tasks;t++) tasks[t]->status=TA_STATUS_PENDING;
    for(int a=0;a<n_agents;a++){agents[a]->n_assigned=0;agents[a]->state=TA_AGENT_IDLE;}
    TACBBAParams p=ta_cbba_params_default();
    p.max_bundle_size=3; p.max_iterations=50;
    TACBBAState* cbba=ta_cbba_create(n_agents,n_tasks,&p);
    ta_cbba_run(cbba,tasks,n_tasks,agents,n_agents);
    int* cbba_assign=ta_cbba_get_assignment(cbba);
    int cbba_count=0;
    for(int t=0;t<n_tasks;t++) if(cbba_assign[t]>=0) cbba_count++;
    printf("Assigned %d/%d tasks, total score: %.2f\n",cbba_count,n_tasks,ta_cbba_total_score(cbba));
    ta_cbba_free(cbba); free(cbba_assign);
    for(int t=0;t<n_tasks;t++) ta_task_free(tasks[t]);
    for(int a=0;a<n_agents;a++) ta_agent_free(agents[a]);
    printf("\n=== Demo Complete ===\n");
    return 0;
}