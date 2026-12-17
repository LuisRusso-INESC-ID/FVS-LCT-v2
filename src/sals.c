/* SALS, simulated annealing local search for the undirected
   Feedback Vertex Set, after S.-M. Qin and H.-J. Zhou, Eur.
   Phys. J. B 87 (2014) 273. The forest is a legal list L: each
   vertex has at most one neighbour earlier in L. A step picks v
   in S at random and puts it just after its earliest neighbour
   in L (or at the head), removing each neighbour of v that would
   break the rule; with d removed, dE = d - 1, accepted with
   probability exp(-dE/T). T starts at T0 and is multiplied by
   alpha after Nt accepted steps; a run stops when its best has
   not changed for Nfail temperatures. Runs restart from scratch
   until the time budget ends.
   Multi-edges, which the paper does not have, count with their
   multiplicity, so a neighbour joined to v by two edges is
   always removed. A temperature also ends after 100 Nt tries, as
   at low T every step may be rejected, which the paper leaves
   open.
   Usage: sals [-r] file move seed tX [alpha Nt Nfail]
   with move ignored (kept for the fvs command line), X seconds
   in total (or sN for N steps), defaults alpha 0.99, Nt 50,
   Nfail 50 as in the paper. With -r the graph is reduced
   first, as in fvs. The ops field of the output counts runs. */

#include "fvsgraph.h"

#include "legal.h"

#ifdef MEASURE
/* Removals of sampled attempted steps: all, those whose tree
   holds no other edge from v (they close no cycle), and the
   fewest that would suffice (greedy of the optimal repair);
   steps with more than the fewest; and the summed acceptance
   probabilities with SALS's count and with the fewest. */
static long mSteps, mRem, mUnn, mOpt, mSeen, mInfl;
static double mPd, mPo;
static int *tid, *par, *mm, *aa, *bq;

static int bfsTree(int u, int qn)
{
  int h = qn;
  tid[u] = u; par[u] = 0; bq[qn++] = u;
  for(; h < qn; h++){
    int x = bq[h];
    aa[x] = 0;
    for(int i = adjB[x]; i < adjB[x + 1]; i++){
      int y = adj[i];
      if(!inF[y] || y == par[x] || tid[y] == u) continue;
      tid[y] = u; par[y] = x; bq[qn++] = y;
    }
  }
  return qn;
}

static double pAcc(int d, double t)
{
  return d <= 1 ? 1.0 : exp((1 - d) / t);
}

static void measure(int v, int d, double t)
{
  if(0 != mSeen++ % 100) return;
  int qn = 0;
  for(int i = adjB[v]; i < adjB[v + 1]; i++){
    int u = adj[i];
    if(!inF[u]) continue;
    if(0 == mm[u]) tid[u] = 0;
    mm[u]++;
  }
  for(int i = adjB[v]; i < adjB[v + 1]; i++)
    if(inF[adj[i]] && 0 == tid[adj[i]]) qn = bfsTree(adj[i], qn);
  for(int i = adjB[v]; i < adjB[v + 1]; i++)
    if(inF[adj[i]]) aa[tid[adj[i]]]++;
  for(int i = 0; i < d; i++) mUnn += 1 == aa[tid[nbs[i]]];
  for(int h = 0; h < qn; h++) aa[bq[h]] = mm[bq[h]];
  int o = 0;
  for(int h = qn - 1; 0 <= h; h--){
    int x = bq[h];
    if(2 <= aa[x]) o++;
    else if(par[x]) aa[par[x]] += aa[x];
  }
  for(int h = 0; h < qn; h++) tid[bq[h]] = 0, mm[bq[h]] = 0;
  mSteps++;
  mRem += d;
  mOpt += o;
  mInfl += o < d;
  mPd += pAcc(d, t);
  mPo += pAcc(o, t);
}
#endif

/* Returns 1 if the step was accepted. */
static int step(int v, double t)
{
  int j, k = gather(v, &j), d = doomed(k, j);
#ifdef MEASURE
  if(0 < d) measure(v, d, t);
#endif
  if(1 < d && (double)rnd() / 4294967296.0 >= exp((1 - d) / t))
    return 0;
  for(int i = 0; i < d; i++) removeL(nbs[i]);
  int p = 0;
  if(j && inF[j]) p = j;
  insertAfter(p, v);
  return 1;
}

static int best;
static double tBest, t0, budget;
static char *bestF;

static void saveBest(void)
{
  if(nS + forced >= best) return;
  best = nS + forced;
  tBest = now() - t0;
  memcpy(bestF, inF, n + 2);
}

static int countS(void)
{
  int k = 0;
  for(int x = 1; x <= n; x++) k += !inF[x];
  return k;
}

static void run(double alpha, int nt, int nfail)
{
  resetState();
  if(0 < nS) insertAfter(0, S[below((uint32_t)nS)]);
  int runBest = nS + forced, still = 0;
  saveBest();
  for(double t = 0.6; still < nfail && 0 < nS; t *= alpha){
    for(int a = 0, k = 0; a < nt && k < 100 * nt && 0 < nS
        && nSteps < maxSteps; k++){
      a += step(S[below((uint32_t)nS)], t);
      nSteps++;
    }
    saveBest();
    still = nS + forced < runBest ? 0 : still + 1;
    if(nS + forced < runBest) runBest = nS + forced;
    if(now() - t0 >= budget || nSteps >= maxSteps) return;
  }
}

int main(int argc, char **argv)
{
  int red = 1 < argc && 0 == strcmp(argv[1], "-r");
  argc -= red; argv += red;
  if(argc < 5 || !strchr("ts", argv[4][0])) return EXIT_FAILURE;
  FILE *f = fopen(argv[1], "r");
  if(NULL == f) return EXIT_FAILURE;
  rs = strtoull(argv[3], NULL, 10) * 2 + 1;
  budget = parseBudget(argv[4]);
  double alpha = 5 < argc ? atof(argv[5]) : 0.99;
  int nt = 6 < argc ? atoi(argv[6]) : 50;
  int nfail = 7 < argc ? atoi(argv[7]) : 50;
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
#ifdef MEASURE
  tid = calloc(n + 2, sizeof *tid);
  par = calloc(n + 2, sizeof *par);
  mm = calloc(n + 2, sizeof *mm);
  aa = calloc(n + 2, sizeof *aa);
  bq = malloc((n + 2) * sizeof *bq);
#endif
  int nv = 0;
  for(int x = 1; x <= n; x++) nv += adjB[x] < adjB[x + 1] || loop[x];
  best = nv + 1;
  t0 = now();
  int ok = 1;
  long runs = 0;
  bestF = malloc(n + 2);
  while(now() - t0 < budget && nSteps < maxSteps){
    run(alpha, nt, nfail);
    runs++;
    ok &= legal() && checkForest();
  }
  memcpy(inF, bestF, n + 2);
  ok &= checkForest() && best == countS();
  printf("V0=%d V=%d E=%d tred=%.4f move=sals best=%d tbest=%.4f "
         "time=%.4f ops=%ld valid=%d steps=%ld", nv0, nv, m, tr,
         best, tBest, now() - t0, runs, ok, nSteps);
#ifdef MEASURE
  printf(" msteps=%ld mrem=%ld munn=%ld mopt=%ld minfl=%ld"
         " mpd=%.1f mpo=%.1f", mSteps, mRem, mUnn, mOpt, mInfl,
         mPd, mPo);
#endif
  printf("\n");
  return EXIT_SUCCESS;
}
