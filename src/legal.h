/* Legal list of Qin and Zhou (2014), shared by sals.c and
   idts.c: the forest L as a list in which each vertex has at
   most one neighbour before it. Order labels give O(1) order
   tests; cnt[x] counts edges from x to earlier vertexes.
   Needs fvsgraph.h. */

static uint64_t *lab;  /* Order labels; 0 head and n+1 tail */
static int *nxt, *prv;
static int *cnt;       /* Edges to earlier vertexes of L */
static int *acc, *nbs; /* Edges from v, per neighbour in L */

static int before(int a, int b){ return lab[a] < lab[b]; }

static void relabel(void)
{
  int k = 0;
  for(int x = nxt[0]; x != n + 1; x = nxt[x]) k++;
  uint64_t g = UINT64_MAX / (uint64_t)(k + 2), l = 0;
  for(int x = nxt[0]; x != n + 1; x = nxt[x]) lab[x] = l += g;
}

static void insertAfter(int p, int v)
{
  if(lab[nxt[p]] - lab[p] < 2) relabel();
  int q = nxt[p];
  lab[v] = lab[p] + (lab[q] - lab[p]) / 2;
  nxt[v] = q; prv[v] = p; nxt[p] = v; prv[q] = v;
  delS(v);
  inF[v] = 1;
  cnt[v] = 0;
  for(int i = adjB[v]; i < adjB[v + 1]; i++){
    int u = adj[i];
    if(!inF[u]) continue;
    if(before(v, u)) cnt[u]++;
    else cnt[v]++;
  }
}

static void removeL(int w)
{
  for(int i = adjB[w]; i < adjB[w + 1]; i++)
    if(inF[adj[i]] && before(w, adj[i])) cnt[adj[i]]--;
  nxt[prv[w]] = nxt[w]; prv[nxt[w]] = prv[w];
  inF[w] = 0;
  addS(w);
}

static void resetState(void)
{
  nS = 0; forced = 0;
  nxt[0] = n + 1; prv[n + 1] = 0;
  lab[0] = 0; lab[n + 1] = UINT64_MAX;
  for(int x = 1; x <= n; x++){
    inF[x] = 0;
    if(adjB[x] == adjB[x + 1] && !loop[x]){ inF[x] = 1; continue; }
    if(loop[x]){ forced++; continue; }
    addS(x);
  }
}

/* Neighbours of v in L with their edge counts, in nbs[0..k);
   j, the earliest, goes in *pj (0 if none). */
static int gather(int v, int *pj)
{
  int k = 0, j = 0;
  for(int i = adjB[v]; i < adjB[v + 1]; i++){
    int u = adj[i];
    if(!inF[u]) continue;
    if(0 == acc[u]++) nbs[k++] = u;
    if(0 == j || before(u, j)) j = u;
  }
  *pj = j;
  return k;
}

/* Neighbours to remove when v goes after j, moved to nbs[0..d). */
static int doomed(int k, int j)
{
  int d = 0;
  for(int i = 0; i < k; i++){
    int u = nbs[i];
    int bad = u == j ? 1 < acc[u] : 1 < cnt[u] + acc[u];
    acc[u] = 0;
    if(bad) nbs[d++] = u;
  }
  return d;
}

/* Arrays for n vertexes, with the list empty. */
static void allocLegal(void)
{
  lab = malloc((n + 2) * sizeof *lab);
  nxt = malloc((n + 2) * sizeof *nxt);
  prv = malloc((n + 2) * sizeof *prv);
  cnt = malloc((n + 2) * sizeof *cnt);
  acc = calloc(n + 2, sizeof *acc);
  nbs = malloc((n + 2) * sizeof *nbs);
}

/* Every vertex of L has at most one earlier neighbour. */
static int legal(void)
{
  for(int x = nxt[0]; x != n + 1; x = nxt[x])
    if(1 < cnt[x]) return 0;
  return 1;
}
