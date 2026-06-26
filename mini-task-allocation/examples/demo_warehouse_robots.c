#include "../include/ta_core.h"
#include "../include/ta_assignment.h"
#include "../include/ta_auction.h"
#include "../include/ta_optimization.h"
#include "../include/ta_utility.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("=== Warehouse Robot Task Allocation ===\n\n");
    int na=10, nt=20;
    TAAgent* agents[10];
    for(int a=0;a<na;a++) {
        char nm[32]; sprintf(nm,"Robot-%d",a);
        agents[a]=ta_agent_create(a,nm,(a%4)*25.0,(a/4)*20.0,1.5);
        ta_agent_set_energy(agents[a],1000.0,1.0);
        ta_agent_add_capability(agents[a],"pick",0.5+(a%3)*0.2);
        ta_agent_add_capability(agents[a],"carry",0.4+(a<5?0.5:0.1));
        ta_agent_add_capability(agents[a],"sort",0.3+0.1*(a%4));
    }
    TATask* tasks[20];
    const char* ttypes[]={"pick","pack","sort","scan","load"};
    for(int t=0;t<nt;t++){
        char nm[32]; sprintf(nm,"%s-%d",ttypes[t%5],t);
        tasks[t]=ta_task_create(t,nm,TA_TYPE_SINGLE_AGENT,(t<5)?TA_PRIORITY_CRITICAL:TA_PRIORITY_NORMAL);
        ta_task_set_location(tasks[t],(t%8)*15.0,(t/8)*20.0);
        ta_task_set_reward(tasks[t],10.0+(t%5)*5.0,2.0);
        ta_task_set_duration(tasks[t],1.0+0.5*(t%3));
        ta_task_set_deadline(tasks[t],t<5?30.0:500.0);
        ta_task_add_requirement(tasks[t],ttypes[t%5],0.3);
    }
    TAAssignmentMatrix* cost=ta_matrix_create(nt,na,true);
    ta_matrix_fill_utility(cost,tasks,nt,agents,na,0.0);
    for(int i=0;i<nt;i++) for(int j=0;j<na;j++){ double u=ta_matrix_get(cost,i,j); ta_matrix_set(cost,i,j,fmax(0.0,20.0-u)); }
    printf("--- Auction-Based Allocation ---\n");
    TAAuction* auction=ta_auction_create(TA_AUCTION_FIRST_PRICE,nt,na,100);
    ta_auction_set_epsilon(auction,0.05);
    int* assign=NULL;
    int assigned=ta_auction_run(auction,cost,&assign);
    printf("Auction assigned %d/%d tasks in %d rounds\n",assigned,nt,auction->current_round);
    double total_util=0;
    for(int t=0;t<nt;t++) if(assign[t]>=0) total_util+=ta_task_utility(agents[assign[t]],tasks[t],0.0);
    printf("Total utility: %.2f\n\n",total_util);
    printf("--- Workload Balance ---\n");
    for(int a=0;a<na;a++) agents[a]->n_assigned=0;
    for(int t=0;t<nt;t++) if(assign[t]>=0) agents[assign[t]]->n_assigned++;
    const TAAgent* cagents[10];
    for(int i=0;i<na;i++) cagents[i]=agents[i];
    TAWorkloadMetrics wm=ta_workload_compute(cagents,na);
    ta_workload_print(&wm);
    free((void*)wm.agent_loads);
    printf("\n--- Genetic Algorithm Optimization ---\n");
    TAGAPopulation* ga=ta_ga_create(100,nt,na,0.05,0.8);
    ta_ga_run(ga,100,cost,NULL,tasks,nt);
    int* ga_best=ta_ga_get_best(ga);
    double ga_util=0;
    for(int t=0;t<nt;t++) if(ga_best[t]>=0) ga_util+=ta_task_utility(agents[ga_best[t]],tasks[t],0.0);
    printf("GA total utility: %.2f (best fitness: %.4f)\n",ga_util,ta_ga_get_best_fitness(ga));
    ta_ga_free(ga); free(ga_best);
    ta_auction_free(auction); ta_matrix_free(cost); free(assign);
    for(int t=0;t<nt;t++) ta_task_free(tasks[t]);
    for(int a=0;a<na;a++) ta_agent_free(agents[a]);
    printf("\n=== Demo Complete ===\n");
    return 0;
}