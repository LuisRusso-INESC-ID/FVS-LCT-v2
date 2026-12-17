/* Simulated annealing for the undirected Feedback Vertex Set,
   after L.M.S. Russo, J. Comput. Sci. 72 (2023) 102110. The
   state is the induced forest F, kept in an LCT; S = V \ F.
   A step picks v in S at random and inserts it into F. Moves:
     rand  (paper) each cycle closed by an edge {v,w} is broken by
           removing a random vertex of the v-w path, w included;
           aborted and undone once the energy bound is exceeded.
     nbr   as rand, but the vertex removed is one of the two
           neighbours of v on the cycle, w or the first vertex
           of the path, at random.
     opt   the fewest vertices to remove for v, computed before
           any change: per tree, a greedy bottom-up pass over the
           virtual tree of v's neighbours (node multiway cut).
   Acceptance as in the paper: l = round(log2((2^32-R)/R)/T),
   accept when l <= d, d = 1 - removed; T grows linearly.
   Usage: fvs file move seed steps [p0 p1 ...]
   with move rand|opt|mix|auto (mix picks one of the two each
   step; auto, the default for any other name, takes opt when the
   graph searched has |E| < 2|V|, else rand),
   steps per run as a multiple of |V|, or tX for a total of X
   seconds, the temperature then following time,
   pairs of starting and ending probabilities (default the three
   ranges of the paper), three runs each from F empty. With -r
   first, the graph is reduced before the search (self-loops,
   degree <= 1, degree-2 bypass, multiplicity <= 2); the result
   is checked against the original graph. With -s before that,
   the schedule is SALS's instead (see sals.c): fvs -s [-r] file
   move seed tX [alpha Nt Nfail], restarting until X seconds
   (or sN for N steps). */

#include "fvsgraph.h"
#include "LCT.h"

static LCT F;
static long ops;          /* LCT operations */

static void resetState(void)
{
  free(F);
  F = allocLCT((unsigned)n);
  nS = 0; forced = 0;
  for(int x = 1; x <= n; x++){
    inF[x] = 0;
    if(adjB[x] == adjB[x + 1] && !loop[x]){ inF[x] = 1; continue; }
    if(loop[x]){ forced++; continue; }
    addS(x);
  }
}

/* Remove x from F: cut its forest edges, put it in S. */
static void evict(int x)
{
  for(int i = adjB[x]; i < adjB[x + 1]; i++)
    if(inF[adj[i]]){ (void)cut(F, x, adj[i]); ops++; }
  inF[x] = 0;
  addS(x);
}

/* Put v in F, linking it to its forest neighbours, which must
   lie in distinct trees. */
static void admit(int v)
{
  delS(v);
  inF[v] = 1;
  for(int i = adjB[v]; i < adjB[v + 1]; i++){
    if(!inF[adj[i]] || adj[i] == v) continue;
    Link(F, v, adj[i]); ops++;
  }
}

/* ---- Paper move: random vertex of each closed cycle ---- */
static int *undoX, nX;
static int nbrOnly; /* nbr: remove only neighbours of v */

static void undoRand(int v)
{
  for(int i = adjB[v]; i < adjB[v + 1]; i++)
    if(inF[adj[i]] && edgeQ(F, v, adj[i])){
      (void)cut(F, v, adj[i]); ops++;
    }
  inF[v] = 0; addS(v);
  for(int i = nX - 1; 0 <= i; i--){
    int x = undoX[i];
    delS(x); inF[x] = 1;
    for(int j = adjB[x]; j < adjB[x + 1]; j++)
      if(inF[adj[j]] && adj[j] != v){
        Link(F, x, adj[j]); ops++;
      }
  }
}

/* Returns d, or 2 if the move was rejected and undone. */
static int moveRand(int v, int ell)
{
  int lim = 1 - ell; /* Removals allowed */
  nX = 0;
  delS(v); inF[v] = 1;
  for(int i = adjB[v]; i < adjB[v + 1]; i++){
    int w = adj[i];
    if(!inF[w]) continue;
    ops++;
    if(0 != LCA(F, v, w)){
      if(nX == lim){ undoRand(v); return 2; }
      reRoot(F, v);
      unsigned h = Access(F, w);
      int i0 = nbrOnly ? (int)(rnd() & 1) * ((int)h - 1) : 0;
      int x = (int)getNode(F, w, 1 + (nbrOnly ? i0
                                   : (int)below(h)));
      ops += 3;
      undoX[nX++] = x;
      evict(x);
      if(x == w) continue;
    }
    Link(F, v, w); ops++;
  }
  return 1 - nX;
}

/* ---- Optimal move: node multiway cut on each tree ---- */
typedef struct { int w, r; } termT;
static termT *T;

static unsigned depthOf(int x){ ops++; return Access(F, x); }

/* DFS order of a and b in their tree, children ordered by id. */
static int dfsCmp(int a, int b)
{
  if(a == b) return 0;
  int c = (int)LCA(F, a, b);
  ops++;
  if(c == a) return -1;
  if(c == b) return 1;
  int d = (int)depthOf(c) + 1;
  int ca = (int)getNode(F, a, d), cb = (int)getNode(F, b, d);
  ops += 2;
  return ca < cb ? -1 : 1;
}

static int cmpTerm(const void *p, const void *q)
{
  const termT *a = p, *b = q;
  if(a->r != b->r) return a->r < b->r ? -1 : 1;
  return dfsCmp(a->w, b->w);
}

typedef struct { int v; unsigned dep; int acc; } stT;
static stT *st;
static int lim; /* Deletions allowed; planning stops past it */

static int fin(stT e)
{
  if(e.acc < 2) return e.acc;
  undoX[nX++] = e.v;
  return 0;
}

/* Virtual tree of T[a..b), bottom-up; deletions go to undoX. */
static void cutGroup(int a, int b)
{
  int sp = 0;
  for(int i = a; i < b; i++){
    int t = T[i].w, mult = 1;
    while(i + 1 < b && T[i + 1].w == t){ mult++; i++; }
    if(0 < sp){
      int l = (int)LCA(F, t, st[sp - 1].v);
      unsigned dl = depthOf(l);
      ops++;
      while(2 <= sp && st[sp - 2].dep >= dl){
        int live = fin(st[--sp]);
        st[sp - 1].acc += live;
      }
      if(st[sp - 1].v != l){
        int live = fin(st[--sp]);
        st[sp].v = l; st[sp].dep = dl; st[sp++].acc = live;
      }
    }
    st[sp].v = t; st[sp].dep = depthOf(t); st[sp++].acc = mult;
    if(nX > lim) return;
  }
  while(1 < sp){
    int live = fin(st[--sp]);
    st[sp - 1].acc += live;
  }
  (void)fin(st[0]);
}

static int planOpt(int v, int ell)
{
  lim = 1 - ell;
  int j = 0;
  nX = 0;
  for(int i = adjB[v]; i < adjB[v + 1]; i++){
    int w = adj[i];
    if(!inF[w]) continue;
    T[j].w = w; T[j++].r = (int)getNode(F, w, 0);
    ops++;
  }
  qsort(T, j, sizeof *T, cmpTerm);
  for(int a = 0; a < j;){
    int b = a + 1;
    while(b < j && T[b].r == T[a].r) b++;
    if(1 < b - a) cutGroup(a, b);
    if(nX > lim) break;
    a = b;
  }
  return 1 - nX;
}

static int moveOpt(int v, int ell)
{
  int d = planOpt(v, ell);
  if(ell > d) return 2;
  for(int i = 0; i < nX; i++) evict(undoX[i]);
  admit(v);
  return d;
}

/* ---- Annealing, as in the paper ---- */
static double temperature(double cp)
{ return log2(cp / (1.0 - cp)) / (-1.0 - 0.5); }

static int getEll(double t)
{
  uint32_t R = rnd();
  if(0 == R) return 1;
  double c = round((log2(-(double)R + 4294967296.0) - log2(R))
                   / t);
  return 1 < c ? 1 : (int)c;
}

static int best;
static double tBest, t0;
static int useOpt; /* 0 rand, 1 opt, 2 mix */

/* ---- SALS schedule (Qin and Zhou 2014) with these moves ----
   Metropolis on dE = d - 1 for d removals: a uniform u in (0,1]
   allows d <= max(1, ceil(-T ln u)), passed as ell = 1 - d. */
static int salsEll(double t)
{
  double x = -t * log((rnd() + 1.0) / 4294967296.0);
  if(x > n) x = n;
  int d = (int)ceil(x);
  return 1 - (d < 1 ? 1 : d);
}

/* One run from F empty; a temperature ends after nt accepted
   steps or 100 nt tries; stops after nfail with no new best. */
static void salsRun(double alpha, int nt, int nfail, double end)
{
  resetState();
  int runBest = nS + forced, still = 0;
  for(double t = 0.6; still < nfail && 0 < nS; t *= alpha){
    for(int a = 0, k = 0; a < nt && k < 100 * nt && 0 < nS
        && nSteps < maxSteps; k++){
      int v = S[below((uint32_t)nS)], ell = salsEll(t);
      int o = 2 == useOpt ? (int)(rnd() & 1) : useOpt;
      nSteps++;
      if(2 == (o ? moveOpt(v, ell) : moveRand(v, ell))) continue;
      a++;
      if(nS + forced >= best) continue;
      best = nS + forced;
      tBest = now() - t0;
    }
    still = nS + forced < runBest ? 0 : still + 1;
    if(nS + forced < runBest) runBest = nS + forced;
    if(now() >= end || nSteps >= maxSteps) return;
  }
}
/* Fraction of the run done: by steps, or by time if budget > 0. */
static double budget, tRun;
static double progress(long i, long steps)
{
  if(0 < budget) return (now() - tRun) / budget;
  return (double)i / steps;
}

static void anneal(double p0, double p1, long steps)
{
  double ts = temperature(p0), te = temperature(p1), t = ts;
  resetState();
  tRun = now();
  for(long i = 0; progress(i, steps) < 1.0 && 0 < nS; i += 32){
    for(int b = 0; b < 32 && 0 < nS; b++){
      int v = S[below((uint32_t)nS)], ell = getEll(t);
      nSteps++;
      int o = 2 == useOpt ? (int)(rnd() & 1) : useOpt;
      int d = o ? moveOpt(v, ell) : moveRand(v, ell);
      if(2 == d || nS + forced >= best) continue;
      best = nS + forced;
      tBest = now() - t0;
    }
    t = ts + (te - ts) * progress(i + 32, steps);
  }
}

static const char *mvName[] = { "rand", "opt", "mix", "nbr" };

/* Move by name, or by the density rule for any other name. */
static int pickMove(const char *s, int nv)
{
  for(int i = 0; i < 4; i++)
    if(0 == strcmp(s, mvName[i])) return i;
  return m < 2 * nv;
}

int main(int argc, char **argv)
{
  static double pr[] = { 0.05, 0.01, 0.01, 0.005, 0.005, 0.001 };
  int sch = 1 < argc && 0 == strcmp(argv[1], "-s");
  argc -= sch; argv += sch;
  int red = 1 < argc && 0 == strcmp(argv[1], "-r");
  argc -= red; argv += red;
  if(argc < 5) return EXIT_FAILURE;
  FILE *f = fopen(argv[1], "r");
  if(NULL == f) return EXIT_FAILURE;
  rs = strtoull(argv[3], NULL, 10) * 2 + 1;
  double mult = 't' == argv[4][0] ? 0.0 : atof(argv[4]);
  int np = 3;
  double *p = pr;
  if(6 < argc){ np = (argc - 5) / 2; p = malloc(2 * np * sizeof *p);
    for(int i = 0; i < 2 * np; i++) p[i] = atof(argv[5 + i]); }
  readGraph(f);
  int nv0 = 0;
  for(int e = 0; e < m0; e++) inFlag(eu[e]), inFlag(ev[e]);
  for(int x = 1; x <= n; x++) nv0 += seen[x];
  double tr = now();
  if(red) reduce();
  else buildCSR(eu, ev, m0);
  tr = now() - tr;
  inF = malloc(n + 1);
  S = malloc((n + 1) * sizeof *S);
  posS = malloc((n + 1) * sizeof *posS);
  undoX = malloc((n + 1) * sizeof *undoX);
  T = malloc((adjB[n + 1] + 1) * sizeof *T);
  st = malloc((2 * adjB[n + 1] + 2) * sizeof *st);
  uf = malloc((n + 1) * sizeof *uf);
  int nv = 0;
  for(int x = 1; x <= n; x++) nv += adjB[x] < adjB[x + 1] || loop[x];
  useOpt = pickMove(argv[2], nv);
  nbrOnly = 3 == useOpt;
  if(nbrOnly) useOpt = 0;
  long steps = (long)(mult * nv);
  if('t' == argv[4][0]) budget = atof(argv[4] + 1) / (3 * np);
  best = nv + 1;
  t0 = now();
  int ok = 1;
  if(sch){
    double alpha = 5 < argc ? atof(argv[5]) : 0.99;
    int nt = 6 < argc ? atoi(argv[6]) : 50;
    int nfail = 7 < argc ? atoi(argv[7]) : 50;
    budget = parseBudget(argv[4]);
    np = 0;
    while(now() - t0 < budget && nSteps < maxSteps){
      salsRun(alpha, nt, nfail, t0 + budget);
      ok &= checkForest();
    }
  }
  for(int r = 0; r < np; r++)
    for(int k = 0; k < 3; k++){
      anneal(p[2 * r], p[2 * r + 1], steps);
      ok &= checkForest();
    }
  printf("V0=%d V=%d E=%d tred=%.4f move=%s best=%d tbest=%.4f "
         "time=%.4f ops=%ld valid=%d steps=%ld\n", nv0, nv, m, tr,
         mvName[nbrOnly ? 3 : useOpt], best, tBest, now() - t0,
         ops, ok, nSteps);
  return EXIT_SUCCESS;
}
