#include "dist_opt_topology.h"
#include "dist_opt_core.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static double do_max(double a, double b) { return a>b?a:b; }

/* ====================================================================
 * Topology Generator
 * ==================================================================== */
TopologyGenerator* topology_create(TopologyType type, int n_nodes) {
    TopologyGenerator* topo = (TopologyGenerator*)calloc(1, sizeof(TopologyGenerator));
    if(!topo) return NULL;
    topo->type = type;
    topo->n_nodes = n_nodes;
    topo->seed = 42;
    return topo;
}

void topology_free(TopologyGenerator* topo) {
    if(!topo) return;
    if(topo->adjacency) do_matrix_free(topo->adjacency);
    if(topo->laplacian) do_matrix_free(topo->laplacian);
    if(topo->degree_matrix) do_matrix_free(topo->degree_matrix);
    if(topo->incidence_matrix) do_matrix_free(topo->incidence_matrix);
    free(topo->node_positions);
    free(topo);
}

void topology_generate(TopologyGenerator* topo) {
    if(!topo) return;
    switch(topo->type) {
        case TOPO_COMPLETE:
            topo->adjacency = topology_complete(topo->n_nodes); break;
        case TOPO_CYCLE:
            topo->adjacency = topology_cycle(topo->n_nodes); break;
        case TOPO_PATH:
            topo->adjacency = topology_path(topo->n_nodes); break;
        case TOPO_STAR:
            topo->adjacency = topology_star(topo->n_nodes); break;
        case TOPO_GRID_2D:
            topo->adjacency = topology_grid_2d(
                (int)sqrt(topo->n_nodes), (int)sqrt(topo->n_nodes)); break;
        case TOPO_RANDOM_ERDOS_RENYI:
            topo->adjacency = topology_erdos_renyi(
                topo->n_nodes, 0.3, topo->seed); break;
        default:
            topo->adjacency = topology_complete(topo->n_nodes); break;
    }
    if(topo->adjacency) {
        topo->laplacian = topology_laplacian_from_adjacency(topo->adjacency);
        GraphMetrics* m = topology_compute_metrics(topo->adjacency);
        if(m) {
            topo->metrics = *m;
            free(m);
        }
    }
}

/* ====================================================================
 * Specific Topologies
 * ==================================================================== */

DOMatrix* topology_complete(int n) {
    DOMatrix* A = do_matrix_create(n, n);
    for(int i=0; i<n; i++)
        for(int j=0; j<n; j++)
            if(i != j) do_matrix_set(A, i, j, 1.0);
    return A;
}

DOMatrix* topology_cycle(int n) {
    DOMatrix* A = do_matrix_create(n, n);
    for(int i=0; i<n; i++) {
        int j = (i+1)%n;
        do_matrix_set(A, i, j, 1.0);
        do_matrix_set(A, j, i, 1.0);
    }
    return A;
}

DOMatrix* topology_path(int n) {
    DOMatrix* A = do_matrix_create(n, n);
    for(int i=0; i<n-1; i++) {
        do_matrix_set(A, i, i+1, 1.0);
        do_matrix_set(A, i+1, i, 1.0);
    }
    return A;
}

DOMatrix* topology_star(int n) {
    DOMatrix* A = do_matrix_create(n, n);
    for(int i=1; i<n; i++) {
        do_matrix_set(A, 0, i, 1.0);
        do_matrix_set(A, i, 0, 1.0);
    }
    return A;
}

static int grid_idx(int r, int c, int cols) { return r*cols + c; }

DOMatrix* topology_grid_2d(int rows, int cols) {
    int n = rows*cols;
    DOMatrix* A = do_matrix_create(n, n);
    for(int r=0; r<rows; r++) {
        for(int c=0; c<cols; c++) {
            int u = grid_idx(r,c,cols);
            if(c+1 < cols) { int v=grid_idx(r,c+1,cols); do_matrix_set(A,u,v,1.0); do_matrix_set(A,v,u,1.0); }
            if(r+1 < rows) { int v=grid_idx(r+1,c,cols); do_matrix_set(A,u,v,1.0); do_matrix_set(A,v,u,1.0); }
        }
    }
    return A;
}

DOMatrix* topology_torus_2d(int rows, int cols) {
    DOMatrix* A = topology_grid_2d(rows, cols);
    /* Wrap around */
    for(int r=0; r<rows; r++) {
        do_matrix_set(A, grid_idx(r,0,cols), grid_idx(r,cols-1,cols), 1.0);
        do_matrix_set(A, grid_idx(r,cols-1,cols), grid_idx(r,0,cols), 1.0);
    }
    for(int c=0; c<cols; c++) {
        do_matrix_set(A, grid_idx(0,c,cols), grid_idx(rows-1,c,cols), 1.0);
        do_matrix_set(A, grid_idx(rows-1,c,cols), grid_idx(0,c,cols), 1.0);
    }
    return A;
}

/* Erdos-Renyi G(n,p): each edge present independently with probability p */
DOMatrix* topology_erdos_renyi(int n, double p, int seed) {
    srand(seed);
    DOMatrix* A = do_matrix_create(n, n);
    for(int i=0; i<n; i++)
        for(int j=i+1; j<n; j++)
            if((double)rand()/RAND_MAX < p) {
                do_matrix_set(A, i, j, 1.0);
                do_matrix_set(A, j, i, 1.0);
            }
    return A;
}

/* Random geometric graph: nodes uniformly in [0,1]^2, connect if dist < radius */
DOMatrix* topology_random_geometric(int n, double radius, int seed) {
    srand(seed);
    double* x = (double*)malloc(n*sizeof(double));
    double* y = (double*)malloc(n*sizeof(double));
    for(int i=0; i<n; i++) {
        x[i] = (double)rand()/RAND_MAX;
        y[i] = (double)rand()/RAND_MAX;
    }
    DOMatrix* A = do_matrix_create(n, n);
    for(int i=0; i<n; i++)
        for(int j=i+1; j<n; j++) {
            double dx = x[i]-x[j], dy = y[i]-y[j];
            if(sqrt(dx*dx+dy*dy) < radius) {
                do_matrix_set(A, i, j, 1.0);
                do_matrix_set(A, j, i, 1.0);
            }
        }
    free(x); free(y);
    return A;
}

/* Watts-Strogatz small-world: start with ring lattice, rewire with prob p */
DOMatrix* topology_small_world(int n, int k_neighbors, double p_rewire,
                                int seed) {
    srand(seed);
    DOMatrix* A = do_matrix_create(n, n);
    /* Ring lattice: each node connected to k/2 neighbors on each side */
    for(int i=0; i<n; i++)
        for(int d=1; d<=k_neighbors/2; d++) {
            int j = (i+d)%n;
            do_matrix_set(A, i, j, 1.0);
            do_matrix_set(A, j, i, 1.0);
        }
    /* Rewire edges */
    for(int i=0; i<n; i++)
        for(int j=i+1; j<n; j++)
            if(do_matrix_get(A,i,j) > 0.5 && (double)rand()/RAND_MAX < p_rewire) {
                do_matrix_set(A, i, j, 0.0);
                do_matrix_set(A, j, i, 0.0);
                int new_j;
                do { new_j = rand()%n; } while(new_j==i || do_matrix_get(A,i,new_j)>0.5);
                do_matrix_set(A, i, new_j, 1.0);
                do_matrix_set(A, new_j, i, 1.0);
            }
    return A;
}

/* Barabasi-Albert scale-free network: preferential attachment */
DOMatrix* topology_scale_free(int n, int m_edges, int seed) {
    srand(seed);
    DOMatrix* A = do_matrix_create(n, n);
    int* deg = (int*)calloc(n, sizeof(int));
    /* Start with a small complete graph of m_edges+1 nodes */
    int m0 = m_edges+1;
    for(int i=0; i<m0; i++)
        for(int j=i+1; j<m0; j++) {
            do_matrix_set(A, i, j, 1.0);
            do_matrix_set(A, j, i, 1.0);
            deg[i]++; deg[j]++;
        }
    /* Add remaining nodes with preferential attachment */
    int total_deg = 2*m0*(m0-1)/2;
    for(int t=m0; t<n; t++) {
        int added = 0;
        while(added < m_edges) {
            for(int i=0; i<t && added<m_edges; i++) {
                double prob = (double)deg[i]/total_deg;
                if((double)rand()/RAND_MAX < prob) {
                    do_matrix_set(A, t, i, 1.0);
                    do_matrix_set(A, i, t, 1.0);
                    deg[t]++; deg[i]++;
                    added++;
                }
            }
        }
        total_deg += 2*m_edges;
    }
    free(deg);
    return A;
}

DOMatrix* topology_bipartite(int m, int n) {
    int total = m+n;
    DOMatrix* A = do_matrix_create(total, total);
    for(int i=0; i<m; i++)
        for(int j=0; j<n; j++) {
            int cj = m+j;
            do_matrix_set(A, i, cj, 1.0);
            do_matrix_set(A, cj, i, 1.0);
        }
    return A;
}

DOMatrix* topology_random_tree(int n, int seed) {
    srand(seed);
    DOMatrix* A = do_matrix_create(n, n);
    for(int i=1; i<n; i++) {
        int parent = rand()%i;
        do_matrix_set(A, i, parent, 1.0);
        do_matrix_set(A, parent, i, 1.0);
    }
    return A;
}

/* ====================================================================
 * Laplacian Operations
 * ==================================================================== */

DOMatrix* topology_laplacian_from_adjacency(const DOMatrix* adj) {
    if(!adj||adj->rows!=adj->cols) return NULL;
    int n = adj->rows;
    DOMatrix* L = do_matrix_create(n, n);
    for(int i=0; i<n; i++) {
        double deg = 0.0;
        for(int j=0; j<n; j++)
            deg += do_matrix_get(adj, i, j);
        do_matrix_set(L, i, i, deg);
        for(int j=0; j<n; j++)
            if(i != j)
                do_matrix_set(L, i, j, -do_matrix_get(adj, i, j));
    }
    return L;
}

DOMatrix* topology_normalized_laplacian(const DOMatrix* adj) {
    if(!adj) return NULL;
    DOMatrix* L = topology_laplacian_from_adjacency(adj);
    if(!L) return NULL;
    int n = L->rows;
    /* D^{-1/2} L D^{-1/2} */
    for(int i=0; i<n; i++) {
        double di = do_matrix_get(L, i, i);
        if(di < 1e-15) continue;
        for(int j=0; j<n; j++) {
            double dj = do_matrix_get(L, j, j);
            if(dj < 1e-15) continue;
            do_matrix_set(L, i, j,
                do_matrix_get(L,i,j)/sqrt(di*dj));
        }
    }
    return L;
}

DOMatrix* topology_signless_laplacian(const DOMatrix* adj) {
    if(!adj) return NULL;
    int n = adj->rows;
    DOMatrix* Q = do_matrix_create(n, n);
    for(int i=0; i<n; i++) {
        double deg = 0.0;
        for(int j=0; j<n; j++)
            deg += do_matrix_get(adj, i, j);
        do_matrix_set(Q, i, i, deg);
        for(int j=0; j<n; j++)
            if(i != j)
                do_matrix_set(Q, i, j, do_matrix_get(adj, i, j));
    }
    return Q;
}

/* ====================================================================
 * Graph Metrics
 * ==================================================================== */

GraphMetrics* topology_compute_metrics(const DOMatrix* adj) {
    if(!adj||adj->rows!=adj->cols) return NULL;
    int n = adj->rows;
    GraphMetrics* m = (GraphMetrics*)calloc(1, sizeof(GraphMetrics));
    m->n_nodes = n;

    /* Degree statistics */
    double sum_deg = 0.0;
    m->max_degree = 0.0;
    m->min_degree = 1e15;
    m->n_edges = 0;
    for(int i=0; i<n; i++) {
        double deg = 0.0;
        for(int j=0; j<n; j++)
            if(i!=j && do_matrix_get(adj,i,j) > 0.5) deg++;
        sum_deg += deg;
        if(deg > m->max_degree) m->max_degree = deg;
        if(deg < m->min_degree) m->min_degree = deg;
        m->n_edges += (int)deg;
    }
    m->n_edges /= 2;  /* Undirected */
    m->avg_degree = sum_deg/n;
    m->edge_density = (n>1) ? (2.0*m->n_edges)/(n*(n-1.0)) : 0.0;

    /* Connected components via BFS */
    int* component = (int*)malloc(n*sizeof(int));
    m->n_connected_components = 0;
    for(int i=0; i<n; i++) component[i] = -1;
    for(int start=0; start<n; start++) {
        if(component[start] >= 0) continue;
        /* BFS from start */
        int* queue = (int*)malloc(n*sizeof(int));
        int head=0, tail=0;
        queue[tail++] = start;
        component[start] = m->n_connected_components;
        while(head < tail) {
            int u = queue[head++];
            for(int v=0; v<n; v++)
                if(do_matrix_get(adj,u,v) > 0.5 && component[v] < 0) {
                    component[v] = m->n_connected_components;
                    queue[tail++] = v;
                }
        }
        free(queue);
        m->n_connected_components++;
    }
    m->is_connected = (m->n_connected_components == 1);
    free(component);

    /* Algebraic connectivity (lambda_2) via inverse power method */
    DOMatrix* L = topology_laplacian_from_adjacency(adj);
    if(L) {
        m->algebraic_connectivity = topology_algebraic_connectivity(L);
        do_matrix_free(L);
    }

    /* Triadic closure: count triangles for clustering coefficient */
    double triangles = 0.0;
    double possible_triples = 0.0;
    for(int i=0; i<n; i++) {
        double deg_i = 0.0;
        for(int j=0; j<n; j++)
            if(do_matrix_get(adj,i,j) > 0.5) deg_i++;
        for(int j=0; j<n; j++)
            for(int k=j+1; k<n; k++)
                if(do_matrix_get(adj,i,j) > 0.5 && do_matrix_get(adj,i,k) > 0.5
                   && do_matrix_get(adj,j,k) > 0.5)
                    triangles++;
        if(deg_i >= 2.0)
            possible_triples += deg_i*(deg_i-1.0)/2.0;
    }
    m->clustering_coefficient = (possible_triples > 1e-15)
        ? triangles/possible_triples : 0.0;

    return m;
}

void topology_free_metrics(GraphMetrics* m) { free(m); }

void topology_print_metrics(const GraphMetrics* m) {
    if(!m) return;
    printf("Graph Metrics (%d nodes, %d edges):\n", m->n_nodes, m->n_edges);
    printf("  Connected: %s (%d components)\n",
           m->is_connected ? "yes" : "no", m->n_connected_components);
    printf("  Degrees: min=%.1f max=%.1f avg=%.3f\n",
           m->min_degree, m->max_degree, m->avg_degree);
    printf("  Edge density: %.4f\n", m->edge_density);
    printf("  Algebraic connectivity: %.6f\n", m->algebraic_connectivity);
    printf("  Clustering coefficient: %.4f\n", m->clustering_coefficient);
}

/* ====================================================================
 * Spectral Analysis
 * ==================================================================== */

double topology_algebraic_connectivity(const DOMatrix* L) {
    if(!L||L->rows!=L->cols) return 0.0;
    int n = L->rows;
    if(n <= 1) return 0.0;

    DOVector* v = do_vector_create(n);
    /* Initialize random, orthogonal to constant vector */
    double mean = 0.0;
    for(int i=0; i<n; i++) {
        v->data[i] = (double)rand()/RAND_MAX - 0.5;
        mean += v->data[i];
    }
    mean /= n;
    for(int i=0; i<n; i++) v->data[i] -= mean;
    double nv = do_vector_norm2(v);
    if(nv > 1e-15) do_vector_scale(v, 1.0/nv);

    /* Inverse power iteration for second smallest eigenvalue */
    DOVector* w = do_vector_create(n);
    double lambda = 0.0;
    for(int iter=0; iter<50; iter++) {
        /* w = L^{-1} * v  (approximately, via Richardson) */
        do_vector_copy_data(v, w);
        for(int inner=0; inner<30; inner++) {
            for(int i=0; i<n; i++) {
                double diag = do_matrix_get(L,i,i);
                if(fabs(diag) > 1e-15) {
                    double s = 0.0;
                    for(int j=0; j<n; j++)
                        if(j!=i) s += do_matrix_get(L,i,j)*w->data[j];
                    w->data[i] = (v->data[i]-s)/diag;
                }
            }
        }
        nv = do_vector_norm2(w);
        if(nv > 1e-15) do_vector_scale(w, 1.0/nv);
        /* Rayleigh quotient */
        DOVector* Lw = do_vector_create(n);
        do_matrix_mul_vec(L, w, Lw);
        lambda = do_vector_dot(w, Lw);
        do_vector_free(Lw);
        do_vector_copy_data(w, v);
    }
    do_vector_free(v);
    do_vector_free(w);
    return lambda;
}

double topology_spectral_radius(const DOMatrix* A) {
    if(!A||A->rows!=A->cols) return 0.0;
    int n = A->rows;
    DOVector* v = do_vector_create(n);
    for(int i=0; i<n; i++) v->data[i] = (double)rand()/RAND_MAX;
    double nv = do_vector_norm2(v);
    if(nv > 1e-15) do_vector_scale(v, 1.0/nv);
    DOVector* w = do_vector_create(n);
    double lambda = 0.0;
    for(int iter=0; iter<30; iter++) {
        do_matrix_mul_vec(A, v, w);
        double nw = do_vector_norm2(w);
        if(nw > 1e-15) do_vector_scale(w, 1.0/nw);
        lambda = do_vector_dot(v, w);
        do_vector_copy_data(w, v);
    }
    do_vector_free(v);
    do_vector_free(w);
    return lambda;
}

/* ====================================================================
 * Communication Weight Design
 * ==================================================================== */

DOMatrix* topology_metropolis_weights(const DOMatrix* adj) {
    if(!adj) return NULL;
    int n = adj->rows;
    int* deg = (int*)calloc(n, sizeof(int));
    for(int i=0; i<n; i++)
        for(int j=0; j<n; j++)
            if(do_matrix_get(adj,i,j) > 0.5 && i!=j) deg[i]++;

    DOMatrix* W = do_matrix_create(n, n);
    for(int i=0; i<n; i++) {
        double row_sum = 0.0;
        for(int j=0; j<n; j++) {
            if(i==j) continue;
            if(do_matrix_get(adj,i,j) > 0.5) {
                double w = 1.0/(1.0+do_max(deg[i],deg[j]));
                do_matrix_set(W,i,j,w);
                row_sum += w;
            }
        }
        do_matrix_set(W,i,i,1.0-row_sum);
    }
    free(deg);
    return W;
}

DOMatrix* topology_optimal_symmetric_weights(const DOMatrix* adj) {
    /* Fallback to Metropolis */
    return topology_metropolis_weights(adj);
}

DOMatrix* topology_max_degree_weights(const DOMatrix* adj) {
    if(!adj) return NULL;
    int n = adj->rows;
    int dmax = 0;
    for(int i=0; i<n; i++) {
        int deg = 0;
        for(int j=0; j<n; j++)
            if(do_matrix_get(adj,i,j)>0.5 && i!=j) deg++;
        if(deg>dmax) dmax=deg;
    }
    double w = 1.0/(dmax+1);
    DOMatrix* W = do_matrix_create(n, n);
    for(int i=0; i<n; i++) {
        do_matrix_set(W,i,i,1.0);
        for(int j=0; j<n; j++) {
            if(do_matrix_get(adj,i,j)>0.5 && i!=j) {
                do_matrix_set(W,i,j,w);
                do_matrix_set(W,i,i,do_matrix_get(W,i,i)-w);
            }
        }
    }
    return W;
}

DOMatrix* topology_local_degree_weights(const DOMatrix* adj) {
    if(!adj) return NULL;
    int n = adj->rows;
    int* deg = (int*)calloc(n, sizeof(int));
    for(int i=0; i<n; i++)
        for(int j=0; j<n; j++)
            if(do_matrix_get(adj,i,j)>0.5 && i!=j) deg[i]++;

    DOMatrix* W = do_matrix_create(n, n);
    for(int i=0; i<n; i++) {
        double row_sum = 0.0;
        for(int j=0; j<n; j++) {
            if(i==j) continue;
            if(do_matrix_get(adj,i,j) > 0.5) {
                double w = 1.0/do_max(deg[i],deg[j]);
                do_matrix_set(W,i,j,w);
                row_sum += w;
            }
        }
        do_matrix_set(W,i,i,1.0-row_sum);
    }
    free(deg);
    return W;
}

/* ====================================================================
 * Connectivity and Resilience
 * ==================================================================== */

bool topology_is_connected(const DOMatrix* adj) {
    if(!adj) return false;
    int n = adj->rows;
    int* visited = (int*)calloc(n, sizeof(int));
    int* queue = (int*)malloc(n*sizeof(int));
    int head=0, tail=0;
    queue[tail++] = 0;
    visited[0] = 1;
    while(head < tail) {
        int u = queue[head++];
        for(int v=0; v<n; v++)
            if(do_matrix_get(adj,u,v)>0.5 && !visited[v]) {
                visited[v] = 1;
                queue[tail++] = v;
            }
    }
    int count = 0;
    for(int i=0; i<n; i++) if(visited[i]) count++;
    free(visited); free(queue);
    return count == n;
}

/* Simulate random node failures */
void topology_random_node_failure(DOMatrix* adj, double fraction, int seed) {
    if(!adj||fraction<=0.0||fraction>1.0) return;
    srand(seed);
    int n = adj->rows;
    int n_remove = (int)(n*fraction);
    /* Select random nodes to remove */
    for(int r=0; r<n_remove; r++) {
        int node = rand()%n;
        /* Remove all edges to/from this node */
        for(int j=0; j<n; j++) {
            do_matrix_set(adj, node, j, 0.0);
            do_matrix_set(adj, j, node, 0.0);
        }
    }
}

/* Largest connected component size after failures */
int topology_largest_component_size(const DOMatrix* adj) {
    if(!adj) return 0;
    int n = adj->rows;
    int* visited = (int*)calloc(n, sizeof(int));
    int max_size = 0;
    for(int start=0; start<n; start++) {
        if(visited[start]) continue;
        /* BFS */
        int* queue = (int*)malloc(n*sizeof(int));
        int head=0, tail=0;
        queue[tail++] = start;
        visited[start] = 1;
        int comp_size = 0;
        while(head < tail) {
            int u = queue[head++];
            comp_size++;
            for(int v=0; v<n; v++)
                if(do_matrix_get(adj,u,v)>0.5 && !visited[v]) {
                    visited[v] = 1;
                    queue[tail++] = v;
                }
        }
        free(queue);
        if(comp_size > max_size) max_size = comp_size;
    }
    free(visited);
    return max_size;
}
