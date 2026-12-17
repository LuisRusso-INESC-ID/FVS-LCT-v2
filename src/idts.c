/* IDTS for the undirected Feedback Vertex Set: an efficient
   reimplementation of the authors' code (idts-undir.cpp, W. Sun,
   J.-K. Hao et al., PeerJ Comput. Sci. 9 (2023) e1245, supp. 6).
   The search is theirs; the legal list of legal.h replaces their
   vectors and linear find calls, so a conflict test costs
   O(deg) instead of O(|L| deg). Changes, besides speed:
   - the tabu tenure and frequency of a swap go to the vertex
     removed, as intended; their index pointed to another one;
   - multi-edges (from -r) count with multiplicity, as in sals.c.
   Rounds: threshold search over all vertices in random order
   (insert free or one-conflict vertices of S; for a vertex of L,
   swap it with a neighbour in S whose only conflict it is, else
   drop it while |S| <= best + delta), then descent (free
   insertions until none), and after depth rounds without a new
   best, if enabled, the frequency-based perturbation.
   Usage: idts [-r] file move seed tX [delta]
   with move idts (as distributed: no perturbation, depth 25,
   beta1 0.01, delta 10) or idtsP (as published: perturbation,
   depth 20, beta1 0.04, delta 1, 4, 10 or 20 for |V| up to 100,
   1000, 3000 or more); a delta argument overrides. */

#include "fvsgraph.h"
#include "legal.h"

static int depth = 25, tt = 1, delta = 10;
static double beta1 = 0.01, beta2 = 0.3;
static int *tabu, *freq, *valid, nValid;
static int best, noImp;
static char *bestF;
static double tBest, t0, end;

static int cur(void){ return nS + forced; }

static void saveBest(int resetNoImp)
{
  if(cur() >= best) return;
  best = cur();
  tBest = now() - t0;
  memcpy(bestF, inF, n + 2);
  if(resetNoImp) noImp = 0;
}

/* Conflicts of v: neighbours of v in L to remove if v goes
   after j, its earliest neighbour; they are left in nbs[0..d). */
static int conflicts(int v, int *pj)
{
  int k = gather(v, pj);
  return doomed(k, *pj);
}

static void put(int v, int j)
{
  insertAfter(j && inF[j] ? j : 0, v);
}

/* v of L leaves for u of S whose only conflict is v. */
static int trySwap(int v, int round, int mark)
{
  for(int i = adjB[v]; i < adjB[v + 1]; i++){
    int u = adj[i], j;
    if(inF[u] || loop[u]) continue;
    if(1 != conflicts(u, &j) || nbs[0] != v) continue;
    if(tabu[v] >= round) continue;
    removeL(v);
    put(u, j);
    if(mark){ tabu[v] = round; freq[v]++; freq[u]++; }
    return 1;
  }
  return 0;
}

static void visitS(int v, int round)
{
  int j, d = conflicts(v, &j);
  if(1 < d) return;
  if(1 == d){
    if(tabu[v] >= round) return;
    int u = nbs[0];
    removeL(u);
    tabu[u] = round;
    freq[u]++;
  }
  put(v, j);
  freq[v]++;
  saveBest(1);
}

static void thresholdSearch(int round)
{
  for(int i = nValid - 1; 0 < i; i--){
    int k = (int)below((uint32_t)i + 1), x = valid[i];
    valid[i] = valid[k]; valid[k] = x;
  }
  for(int i = 0; i < nValid; i++){
    if(0 == (i & 63) && now() >= end) return;
    int v = valid[i];
    nSteps++;
    if(!inF[v]){ visitS(v, round); continue; }
    if(trySwap(v, round, 1)) continue;
    if(cur() < delta || cur() - delta > best) continue;
    removeL(v);
    freq[v]++;
  }
}

/* Free insertions until none is left; with lim, only vertexes
   whose tenure has ended. */
static void descent(int round, int lim, int resetNoImp)
{
  for(int flag = 1; flag && now() < end; ){
    flag = 0;
    for(int i = 0; i < nS; i++){
      int v = S[i], j;
      if(lim && tabu[v] > round) continue;
      if(0 != conflicts(v, &j)) continue;
      put(v, j);
      freq[v]++;
      flag = 1;
      i--;
      saveBest(resetNoImp);
    }
  }
}

static int byFreq(const void *a, const void *b)
{
  return freq[*(const int *)b] - freq[*(const int *)a];
}

static void perturb(int round)
{
  int k = 0;
  for(int x = nxt[0]; x != n + 1; x = nxt[x]) nbs[k++] = x;
  int *c = malloc((k + 1) * sizeof *c);
  memcpy(c, nbs, k * sizeof *c);
  qsort(c, k, sizeof *c, byFreq);
  int i = 0;
  for(; i < k * beta1; i++){
    removeL(c[i]);
    tabu[c[i]] = round + tt;
  }
  for(; i < k * (beta1 + beta2); i++)
    if(inF[c[i]]) trySwap(c[i], round, 0);
  free(c);
}

int main(int argc, char **argv)
{
  int red = 1 < argc && 0 == strcmp(argv[1], "-r");
  argc -= red; argv += red;
  if(argc < 5 || 't' != argv[4][0]) return EXIT_FAILURE;
  FILE *f = fopen(argv[1], "r");
  if(NULL == f) return EXIT_FAILURE;
  int pert = 0 == strcmp(argv[2], "idtsP");
  rs = strtoull(argv[3], NULL, 10) * 2 + 1;
  readGraph(f);
  int nv0 = 0;
  for(int e = 0; e < m0; e++) inFlag(eu[e]), inFlag(ev[e]);
  for(int x = 1; x <= n; x++) nv0 += seen[x];
  double tr = now();
  if(red) reduce();
  else buildCSR(eu, ev, m0);
  tr = now() - tr;
  inF = malloc(n + 2);
  S = malloc((n + 1) * sizeof *S);
  posS = malloc((n + 1) * sizeof *posS);
  uf = malloc((n + 1) * sizeof *uf);
  allocLegal();
  tabu = calloc(n + 2, sizeof *tabu);
  freq = calloc(n + 2, sizeof *freq);
  valid = malloc((n + 1) * sizeof *valid);
  bestF = malloc(n + 2);
  for(int x = 1; x <= n; x++)
    if(adjB[x] < adjB[x + 1] && !loop[x]) valid[nValid++] = x;
  int nv = 0;
  for(int x = 1; x <= n; x++) nv += adjB[x] < adjB[x + 1] || loop[x];
  if(pert){
    depth = 20; beta1 = 0.04;
    delta = nv <= 100 ? 1 : nv <= 1000 ? 4 : nv <= 3000 ? 10 : 20;
  }
  if(5 < argc) delta = atoi(argv[5]);
  t0 = now();
  end = t0 + parseBudget(argv[4]);
  resetState();
  best = cur() + 1;
  saveBest(1);
  long rounds = 0;
  int ok = 1;
  while(now() < end){
    rounds++;
    noImp++;
    thresholdSearch((int)rounds);
    descent((int)rounds, 0, 1);
    ok &= legal();
    if(noImp != depth || !pert) continue;
    perturb((int)rounds);
    noImp = 0;
    memset(freq, 0, (n + 2) * sizeof *freq);
    descent((int)rounds, 1, 0);
  }
  memcpy(inF, bestF, n + 2);
  int k = 0;
  for(int x = 1; x <= n; x++) k += !inF[x];
  ok &= checkForest() && k == best;
  printf("V0=%d V=%d E=%d tred=%.4f move=%s best=%d tbest=%.4f "
         "time=%.4f ops=%ld valid=%d steps=%ld\n", nv0, nv, m, tr,
         pert ? "idtsP" : "idts", best, tBest, now() - t0, rounds,
         ok, nSteps);
  return EXIT_SUCCESS;
}
