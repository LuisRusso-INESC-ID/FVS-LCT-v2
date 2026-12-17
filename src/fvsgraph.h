/* Shared by the FVS searches: input, reductions, random
   numbers, the S set and the final forest check. */

#define _POSIX_C_SOURCE 200809L
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <time.h>

static int n, m;          /* Vertexes 1..n */
static int *adjB, *adj;   /* CSR adjacency, multi-edges kept */
static char *loop;        /* Vertexes with self-loops */
static char *inF;
static int *S, *posS, nS; /* Candidates in S, with positions */
static int forced;        /* Self-loop vertexes, always in S */
static long nSteps;       /* annealing steps */
static long maxSteps = 1L << 62;

/* Budget tX is X seconds; sN is N steps, with at most 600 s. */
static double parseBudget(const char *a)
{
  if('s' != a[0]) return atof(a + 1);
  maxSteps = atol(a + 1);
  return 600.0;
}

/* ---- Random numbers: PCG32 ---- */
static uint64_t rs;
static uint32_t rnd(void)
{
  uint64_t x = rs;
  rs = x * 6364136223846793005ULL + 1442695040888963407ULL;
  uint32_t s = (uint32_t)(((x >> 18) ^ x) >> 27);
  uint32_t r = (uint32_t)(x >> 59);
  return (s >> r) | (s << ((32 - r) & 31));
}

static uint32_t below(uint32_t k)
{ return (uint32_t)(((uint64_t)rnd() * k) >> 32); }

/* CPU time of this process, so budgets do not depend on load. */
static double now(void)
{
  struct timespec ts;
  clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &ts);
  return ts.tv_sec + 1e-9 * ts.tv_nsec;
}

/* ---- Input ---- */
static int m0, *eu, *ev; /* Original edges */

static void readGraph(FILE *f)
{
  int cap = 1024, u, v;
  eu = malloc(cap * sizeof *eu);
  ev = malloc(cap * sizeof *ev);
  while(2 == fscanf(f, "%d %d", &u, &v)){
    if(m0 == cap){
      cap *= 2;
      eu = realloc(eu, cap * sizeof *eu);
      ev = realloc(ev, cap * sizeof *ev);
    }
    eu[m0] = u + 1; ev[m0++] = v + 1;
    if(u + 1 > n) n = u + 1;
    if(v + 1 > n) n = v + 1;
  }
  loop = calloc(n + 1, 1);
}

static void buildCSR(const int *a, const int *b, int k)
{
  m = k;
  adjB = calloc(n + 2, sizeof *adjB);
  for(int e = 0; e < k; e++){
    if(a[e] == b[e]){ loop[a[e]] = 1; continue; }
    adjB[a[e] + 1]++; adjB[b[e] + 1]++;
  }
  for(int x = 1; x <= n; x++) adjB[x + 1] += adjB[x];
  int *c = malloc((n + 1) * sizeof *c);
  memcpy(c, adjB, (n + 1) * sizeof *c);
  adj = malloc((adjB[n + 1] + 1) * sizeof *adj);
  for(int e = 0; e < k; e++){
    if(a[e] == b[e]) continue;
    adj[c[a[e]]++] = b[e];
    adj[c[b[e]]++] = a[e];
  }
  free(c);
}

/* ---- Reductions: loops, degree <= 1, degree 2, mult <= 2 ---- */
typedef struct { int x, c; } nbT;
static nbT **nb;        /* Neighbours with multiplicity 1 or 2 */
static int *nbN, *nbCap, *deg, *queue, qn;
static char *gone, *queued;

static void push(int x)
{
  if(gone[x] || queued[x]) return;
  queued[x] = 1; queue[qn++] = x;
}

static int findNb(int u, int x)
{
  for(int i = 0; i < nbN[u]; i++) if(nb[u][i].x == x) return i;
  return -1;
}

/* Adds c copies of {u,x}, u != x, keeping at most two. */
static void addNb(int u, int x, int c)
{
  int i = findNb(u, x);
  if(-1 == i){
    if(nbN[u] == nbCap[u]){
      nbCap[u] = 2 * nbCap[u] + 2;
      nb[u] = realloc(nb[u], nbCap[u] * sizeof **nb);
    }
    i = nbN[u]++;
    nb[u][i].x = x; nb[u][i].c = 0;
  }
  int k = nb[u][i].c + c > 2 ? 2 : nb[u][i].c + c;
  deg[u] += k - nb[u][i].c;
  nb[u][i].c = k;
}

static void dropNb(int u, int x)
{
  int i = findNb(u, x);
  deg[u] -= nb[u][i].c;
  nb[u][i] = nb[u][--nbN[u]];
  push(u);
}

/* v leaves the graph; forced puts it in S. */
static void removeV(int v, int forcedV)
{
  for(int i = 0; i < nbN[v]; i++) dropNb(nb[v][i].x, v);
  nbN[v] = 0; deg[v] = 0;
  gone[v] = 1;
  if(forcedV) loop[v] = 1;
}

static void reduceV(int v)
{
  if(loop[v]){ removeV(v, 1); return; }
  if(deg[v] <= 1){ removeV(v, 0); return; }
  if(2 != deg[v]) return;
  int u = nb[v][0].x;
  if(1 == nbN[v]){ /* Double edge to u: u gets a loop */
    removeV(v, 0);
    loop[u] = 1; push(u);
    return;
  }
  int w = nb[v][1].x;
  removeV(v, 0);
  addNb(u, w, 1); addNb(w, u, 1);
}

static void reduce(void)
{
  nb = calloc(n + 1, sizeof *nb);
  nbN = calloc(n + 1, sizeof *nbN);
  nbCap = calloc(n + 1, sizeof *nbCap);
  deg = calloc(n + 1, sizeof *deg);
  queue = malloc((n + 1) * sizeof *queue);
  gone = calloc(n + 1, 1);
  queued = calloc(n + 1, 1);
  char *has = calloc(n + 1, 1);
  for(int e = 0; e < m0; e++){
    has[eu[e]] = has[ev[e]] = 1;
    if(eu[e] == ev[e]){ loop[eu[e]] = 1; continue; }
    addNb(eu[e], ev[e], 1); addNb(ev[e], eu[e], 1);
  }
  for(int x = 1; x <= n; x++) if(has[x]) push(x);
  while(0 < qn){
    int v = queue[--qn];
    queued[v] = 0;
    if(!gone[v]) reduceV(v);
  }
  int k = 0, *a = malloc((2 * m0 + 1) * sizeof *a);
  int *b = malloc((2 * m0 + 1) * sizeof *b);
  for(int x = 1; x <= n; x++)
    for(int i = 0; i < nbN[x]; i++)
      for(int c = 0; x < nb[x][i].x && c < nb[x][i].c; c++){
        a[k] = x; b[k++] = nb[x][i].x;
      }
  buildCSR(a, b, k);
  free(a); free(b); free(has);
}

/* ---- State ---- */
static void addS(int x){ posS[x] = nS; S[nS++] = x; }

static void delS(int x)
{
  int y = S[--nS];
  S[posS[x]] = y; posS[y] = posS[x];
}

/* The final state must leave an induced forest. */
static int *uf;
static int find(int x)
{
  while(uf[x] != x) x = uf[x] = uf[uf[x]];
  return x;
}

/* S must leave an induced forest of the original graph. */
static char *seen;
static void inFlag(int x)
{
  if(NULL == seen) seen = calloc(n + 1, 1);
  seen[x] = 1;
}

static int checkForest(void)
{
  for(int x = 1; x <= n; x++) uf[x] = x;
  for(int e = 0; e < m0; e++){
    if(!inF[eu[e]] || !inF[ev[e]]) continue;
    int a = find(eu[e]), b = find(ev[e]);
    if(a == b) return 0;
    uf[a] = b;
  }
  return 1;
}

