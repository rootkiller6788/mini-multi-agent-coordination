#include "../include/ta_core.h"
#include <stdio.h>
int main(void) {
    printf("Hello from minimal test\n");
    TATask* t = ta_task_create(1, "test", TA_TYPE_SINGLE_AGENT, TA_PRIORITY_NORMAL);
    printf("Task created: %p\n", (void*)t);
    ta_task_free(t);
    printf("OK\n");
    return 0;
}
