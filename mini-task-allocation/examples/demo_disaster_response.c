#include "../include/ta_core.h"
#include "../include/ta_assignment.h"
#include "../include/ta_consensus.h"
#include "../include/ta_optimization.h"
#include "../include/ta_utility.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("=== Disaster Response Task Allocation ===\n\n");
    int na=6, nt=10;
    TAAgent* agents[6];
    const char* atypes[]={"Drone-Scout","Drone-Scout","Ground-Rover","Ground-Rover","Heavy-Lifter","Medic-Bot"};
    double ax[]={0,5,10,20,30,0}, ay[]={0,10,0,15,0,20};
    for(int a=0;a<na;a++){
        agents[a]=ta_agent_create(a,atypes[a],ax[a],ay[a],a<2?4.0:a<4?2.0:1.0);
        ta_agent_set_energy(agents[a],800.0-a*50.0,0.8);
        if(a<2){ ta_agent_add_capability(agents[a],"aerial_survey",0.9); ta_agent_add_capability(agents[a],"thermal_camera",0.8); }
        else if(a<4){ ta_agent_add_capability(agents[a],"ground_survey",0.9); ta_agent_add_capability(agents[a],"radiation_sensor",0.85); }
        else if(a==4){ ta_agent_add_capability(agents[a],"heavy_lift",0.9); ta_agent_add_capability(agents[a],"debris_clear",0.8); }
        else { ta_agent_add_capability(agents[a],"medical_aid",0.95); ta_agent_add_capability(agents[a],"vital_signs",0.9); }
    }
    TATask* tasks[10];
    const char* tnames[]={"Aerial Survey","Radiation Scan","Debris Clearance","Heavy Rescue-1","Heavy Rescue-2","Medical Triage","Supply Delivery","Comms Setup","Evacuation Route","Damage Assess"};
    double tx[]={15,35,20,30,5,40,10,25,15,45}, ty[]={5,15,10,20,25,5,15,10,25,20};
    double trews[]={40,35,50,60,100,90,80,45,30,55};
    TAPriority tpri[]={TA_PRIORITY_HIGH,TA_PRIORITY_NORMAL,TA_PRIORITY_CRITICAL,TA_PRIORITY_EMERGENCY,TA_PRIORITY_CRITICAL,TA_PRIORITY_HIGH,TA_PRIORITY_EMERGENCY,TA_PRIORITY_HIGH,TA_PRIORITY_NORMAL,TA_PRIORITY_CRITICAL};
    for(int t=0;t<nt;t++){
        tasks[t]=ta_task_create(t,tnames[t],TA_TYPE_SINGLE_AGENT,tpri[t]);
        ta_task_set_location(tasks[t],tx[t],ty[t]);
        ta_task_set_reward(tasks[t],trews[t],10.0);
        ta_task_set_duration(tasks[t],3.0+t%4);
        ta_task_set_deadline(tasks[t],t<3?20.0:t<6?50.0:200.0);
    }
    ta_task_add_requirement(tasks[0],"aerial_survey",0.7);
    ta_task_add_requirement(tasks[1],"radiation_sensor",0.7);
    ta_task_add_requirement(tasks[2],"debris_clear",0.7);
    ta_task_add_requirement(tasks[3],"heavy_lift",0.8);
    ta_task_add_requirement(tasks[4],"heavy_lift",0.7);
    ta_task_add_requirement(tasks[5],"medical_aid",0.8);
    ta_task_add_requirement(tasks[6],"carry",0.4);
    ta_task_add_requirement(tasks[7],"ground_survey",0.6);
    ta_task_add_requirement(tasks[8],"aerial_survey",0.6);
    ta_task_add_requirement(tasks[9],"aerial_survey",0.5);
    TAConstraintSet* cs=ta_constraint_set_create();
    ta_constraint_add_ordering(cs,1,2);
    ta_constraint_add_ordering(cs,2,3);
    ta_constraint_add_ordering(cs,0,8);
    ta_constraint_add_time_window(cs,5,0,30);
    printf("--- Time-Critical Allocation ---\n");
    TASystemConfig cfg=ta_config_default();
    cfg.n_tasks=nt; cfg.n_agents=na; cfg.default_strategy=TA_STRATEGY_OPTIMAL;
    TAAllocationResult* res=ta_result_create();
    ta_allocate_execute(res,tasks,nt,agents,na,&cfg);
    printf("Allocated %d/%d tasks, total utility: %.2f\n\n",res->n_assignments,nt,res->total_utility);
    printf("--- CBBA Reallocation ---\n");
    TACBBAParams p=ta_cbba_params_default(); p.max_bundle_size=3;
    TACBBAState* cbba=ta_cbba_create(na,nt,&p);
    ta_cbba_run(cbba,tasks,nt,agents,na);
    printf("CBBA converged: %d, score: %.2f\n",ta_cbba_has_converged(cbba),ta_cbba_total_score(cbba));
    ta_cbba_free(cbba);
    printf("\n--- EDF Scheduling ---\n");
    int* order=ta_earliest_deadline_first(tasks,nt);
    printf("Makespan: %.2f\n",ta_makespan((const TATask**)tasks,nt,order));
    free(order);
    ta_constraint_set_free(cs); ta_result_free(res);
    for(int t=0;t<nt;t++) ta_task_free(tasks[t]);
    for(int a=0;a<na;a++) ta_agent_free(agents[a]);
    printf("\n=== Demo Complete ===\n");
    return 0;
}