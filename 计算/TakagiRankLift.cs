// Reproduce the search from the 2134-bit word J to the three rank-15 words.
// Search results require exact verification. The slope bound and beam
// widths below only restrict candidate generation. No result depends on
// the absence of a candidate or the order of search.
// From the calculation directory, in a fresh 64-bit PowerShell 7 session:
//   Add-Type -TypeDefinition (Get-Content -Raw ./TakagiRankLift.cs)
//   $j = python -B -c "from synchronized_rank_fourteen import J; print(J)"
//   [TakagiRankLift]::Search($j, 25000)
// The printed suffixes are appended to J. The exact verification is in
// synchronized_rank_fifteen.py. Caches trade memory for speed.
using System;
using System.Linq;
using System.Collections.Generic;

public class TakagiRankLift
{
    // Pack (d,k) as 128*d+k, reserving 0 for states outside the search band.
    // A vector of the four permanent lower tracks fits in a 64-bit word.
    const string W = "1001000000111000010011001010010111111010011100000010000010001101001111000011110011110000110111000000101110110001100111110011111111001110100101011010101100111110";
    const int K = 128, S = 16384, B = 14, N = 160;
    static int[] start =
    {
        5 * K + 3,
        15 * K + 10,
        9 * K + 7,
        3 * K + 2
    };
    static int[][] F =
    {
        new int[S],
        new int[S]
    };
    static int[][] G = new int[4][];
    static int[] allow = new int[S];
    static int[][] prev0 = new int[4][], prev1 = new int[4][];
    static ulong[] phases = new ulong[N];
    static int D = 4;
    static ulong val(int x)
    {
        return (ulong)(uint)x;
    }

    static int pop(ulong X, int i)
    {
        return (int)(X >> (B * i)) & 16383;
    }

    static int run(int s, string w)
    {
        if (s == 0)
            return 0;
        if (w.Length <= 80 && s / K < 88)
        {
            int tmp = s;
            foreach (char ch in w)
                tmp = F[ch - 48][tmp];
            if (tmp > 0)
                return tmp;
        }

        int d = s / K, k = s % K;
        foreach (char ch in w)
        {
            int z = 2 * k + ch - 48;
            if (z <= d)
            {
                d++;
                k = z;
            }
            else
            {
                k = z - d - 1;
                d--;
            }
        }

        return d < K ? d * K + k : 0;
    }

    static ulong fw(ulong X, int c)
    {
        int[] g = G[c];
        ulong Y = 0;
        for (int i = 0; i < D; i++)
            Y |= val(g[pop(X, i)]) << (B * i);
        return Y;
    }

    static void init()
    {
        for (int d = 1; d < K; d++)
            for (int k = 0; k < d; k++)
                for (int b = 0; b <= 1; b++)
                {
                    int t = 2 * k + b, z = t <= d ? (d + 1) * K + t : (d - 1) * K + t - d - 1;
                    if (z >= S)
                        z = 0;
                    F[b][d * K + k] = z;
                }

        for (int c = 0; c < 4; c++)
        {
            prev0[c] = new int[S];
            prev1[c] = new int[S];
            G[c] = new int[S];
            for (int d = 1; d < K; d += 2)
                for (int k = 0; k < d; k++)
                {
                    int x = d * K + k, y = F[c & 1][F[c >> 1][x]];
                    G[c][x] = y;
                    if (y == 0)
                        continue;
                    allow[y] |= 1 << c;
                    if (prev0[c][y] == 0)
                        prev0[c][y] = x;
                    else if (prev1[c][y] == 0)
                        prev1[c][y] = x;
                    else
                        throw new Exception();
                }
        }

        for (int j = 0; j < D; j++)
            phases[0] |= val(start[j]) << (B * j);
        for (int i = 0; i < N; i++)
        {
            ulong X = phases[i], Y = 0;
            for (int j = 0; j < D; j++)
                Y |= val(F[W[i] - 48][pop(X, j)]) << (B * j);
            if (i + 1 < N)
                phases[i + 1] = Y;
            else if (Y != phases[0])
                throw new Exception();
        }
    }

    static int valid(ulong X)
    {
        int a = 15;
        for (int i = 0; i < D && a != 0; i++)
            a &= allow[pop(X, i)];
        return a;
    }

    // Generate short simultaneous loops. Reverse 18 bits and enumerate
    // prefixes of at most 20 bits, joining on the four-track vector.
    // 'allow' removes any vector with no common two-bit predecessor.
    struct Back
    {
        public int j;
        public int c;
        public int nxt;
        public Back(int y, int z, int r)
        {
            j = y;
            c = z;
            nxt = r;
        }
    }

    static Dictionary<ulong, int> back = new Dictionary<ulong, int>();
    static List<Back> bs = new List<Back>();
    static int R = 10, L = 14;
    static int[] per = new int[50];
    static void rev(ulong X, int j, int l, int c, int mask)
    {
        if (l == R)
        {
            if (!back.TryGetValue(X, out int h))
                h = -1;
            back[X] = bs.Count;
            bs.Add(new Back(j, c, h));
            return;
        }

        for (int z = 0; z < 4; z++)
            if ((mask & (1 << z)) != 0)
            {
                int[] a = prev0[z], b = prev1[z];
                expand(X, 0, 0, 15, j, l + 2, c | (z << l), a, b);
            }
    }

    static void expand(ulong X, int i, ulong Y, int mask, int j, int l, int c, int[] a, int[] b)
    {
        if (i == D)
        {
            per[l]++;
            rev(Y, j, l, c, mask);
            return;
        }

        int s = pop(X, i);
        int p = a[s], m = allow[p] & mask;
        if (m != 0)
            expand(X, i + 1, Y | (val(p) << (B * i)), m, j, l, c, a, b);
        p = b[s];
        m = allow[p] & mask;
        if (m != 0)
            expand(X, i + 1, Y | (val(p) << (B * i)), m, j, l, c, a, b);
    }

    static long[] cnt = new long[50];
    static void fwd(ulong X, int i, int l, int c)
    {
        if (back.TryGetValue(X, out int h))
        {
            while (h != -1)
            {
                Back z = bs[h];
                cnt[l]++;
                candidate(i, z.j, l + R, ((long)c << R) | val32(z.c));
                h = z.nxt;
            }
        }

        if (l == L)
            return;
        for (int z = 0; z < 4; z++)
        {
            ulong Y = fw(X, z);
            fwd(Y, i, l + 2, (c << 2) | z);
        }
    }

    static long val32(int x)
    {
        return (long)(uint)x;
    }

    static void explore(int r, int l)
    {
        R = r;
        L = l;
        back.Clear();
        bs.Clear();
        Array.Clear(per, 0, 50);
        Array.Clear(cnt, 0, 50);
        rev(phases[0], 0, 0, 0, valid(phases[0]));
        Console.WriteLine("Back {0}, size {1}, counts {2}", R, back.Count, String.Join(",", per.Take(R + 1)));
        fwd(phases[0], 0, 0, 0);
        Console.WriteLine("Fwd {0}, size {1}, counts {2}", L, cnt.Sum(), String.Join(",", cnt.Take(L + 1)));
    }

    // Only a preliminary filter. A boundary gate is checked exactly after
    // the full periodic word has been assembled.
    static bool maybeGate(string w, int j, int d)
    {
        int n = w.Length;
        for (int a = 1; a <= d; a++)
            if (w[(j + a) % n] != '0')
                return false;
        for (int a = 1; a <= n; a++)
        {
            char c = w[(j + d + a) % n];
            if (c != (a % 2 == 0 ? '1' : '0'))
                return c == '0';
        }

        return true;
    }

    static List<string> Ls = new List<string>();
    static void candidate(int i, int j, int l, long c)
    {
        string q = Convert.ToString(c, 2).PadLeft(l, '0');
        Ls.Add(q);
    }

    static List<int> states = new List<int>();
    static bool goodLoop(string w)
    {
        for (int h = 0; h < D; h++)
        {
            int s = start[h];
            for (int p = 0; p < w.Length; p++)
            {
                int bit = w[p] - 48, d = s / K;
                if (2 * (s % K) + bit == d + 1 && p + 1 + d < w.Length && maybeGate(w, p, d))
                    return false;
                s = F[bit][s];
            }
        }

        return true;
    }

    static bool reachesGate(string w, int s, out int pos)
    {
        for (int p = 0; p < w.Length && s != 0; p++)
        {
            int bit = w[p] - 48, d = s / K;
            if (2 * (s % K) + bit == d + 1 && p + d + 1 < w.Length && maybeGate(w, p, d))
            {
                pos = p;
                return true;
            }

            s = F[bit][s];
        }

        pos = -1;
        return false;
    }

    static void mk(int h = 25, int r = 18, int l = 20)
    {
        init();
        explore(r, l);
        for (int d = 1; d <= h; d += 2)
            for (int k = 0; k < d; k++)
            {
                int s = d * K + k;
                if (!start.Take(D).Contains(s))
                    states.Add(s);
            }

        Ls = Ls.Where(w => goodLoop(w)).ToList();
        Console.WriteLine("valid loops " + Ls.Count);
    }

    struct Bridge
    {
        public string w;
        public int f0, f1, e0, e1, p;
        public override string ToString()
        {
            return f0 + "->" + f1 + " " + e0 + "->" + e1 + " " + p + " " + w;
        }
    }

    static List<Bridge> bridges = new List<Bridge>();
    // Seek one short loop where a new trajectory has a gate and a lower
    // trajectory coincides with the first zero-slope exit of that gate.
    static void findGates(List<int> inp, int ymax)
    {
        foreach (int s in inp)
            foreach (string w in Ls)
            {
                if (!reachesGate(w, s, out int p))
                    continue;
                int y = run(s, w);
                if (y == 0 || y / K > ymax || start.Take(D).Contains(y))
                    continue;
                int t = run(s, w.Substring(0, p)), d = t / K;
                int j = p + d + 2;
                if (j >= w.Length || w[j] != '0')
                    continue;
                int b = run(K, w.Substring(j + 1));
                if (b == y || b == 0 || b / K > ymax || start.Take(D).Contains(b))
                    continue;
                foreach (int z in inp)
                    if (z != s && run(z, w) == b)
                    {
                        bridges.Add(new Bridge { w = w, f0 = s, f1 = y, e0 = z, e1 = b, p = p });
                    }
            }
    }

    static bool core(int s)
    {
        return s == 0 || s == start[0] || s == start[1] || s == start[2] || s == start[3];
    }

    static int code(int a, int b)
    {
        return (a << 14) | b;
    }

    static int[] Y = new int[S];
    static bool[][] good;
    static int[] entry;
    static int r, caseId;
    static HashSet<int> goals = new HashSet<int>();
    static Dictionary<int, List<Bridge>> byInput = new Dictionary<int, List<Bridge>>();
    // Mark the allowable inputs for each old gate. Outputs of the carrier
    // on yet-unused trajectories form the list of possible upper-track goals.
    static void prepare(string w, int[] pos)
    {
        int sink = run((27 * K + 13), w.Substring(160));
        goals.Clear();
        r = pos.Length;
        good = new bool[r][];
        entry = new int[r + 1];
        for (int u = 0; u < r; u++)
        {
            good[u] = new bool[S];
            int p = pos[u], d = (p == 205 || p == 1061 || p == 1401) ? 2 : 4, s = d * K + (d + 1 - (w[p] - 48)) / 2;
            if (2 * (s % K) + w[p] - 48 != d + 1)
                throw new Exception();
            entry[u] = run(s, w.Substring(p));
            if (core(entry[u]))
                throw new Exception();
            string prefix = w.Substring(0, p);
            for (int m = 1; m <= 119; m += 2)
                for (int k = 0; k < m; k++)
                {
                    int z = m * K + k;
                    good[u][z] = run(z, prefix) == s;
                }
        }

        // Rank six requires going through the very first gate, before possible merging.
        for (int m = 1; m <= 119; m += 2)
            for (int k = 0; k < m; k++)
            {
                int z = m * K + k, y = run(z, w);
                Y[z] = 0;
                if (core(y) || entry.Contains(y) || y == sink || y / K > 105)
                    continue;
                Y[z] = y;
                goals.Add(y);
            }

        if (byInput.Count == 0)
            foreach (var b in bridges)
            {
                int id = code(b.f0, b.e0);
                if (!byInput.TryGetValue(id, out var g))
                    byInput[id] = g = new List<Bridge>();
                g.Add(b);
            }

        Console.WriteLine("case " + caseId + " states " + String.Join(",", entry) + " goals " + String.Join(",", goals) + " good " + String.Join(",", good.Select(a => a.Count(b => b))));
    }

    static ushort[][] cache = new ushort[S][];
    static ushort[] lut(int s)
    {
        if (cache[s] != null)
            return cache[s];
        ushort[] c = new ushort[Ls.Count];
        for (int i = 0; i < c.Length; i++)
            c[i] = (ushort)run(s, Ls[i]);
        return cache[s] = c;
    }

    static bool ok(int[] v)
    {
        for (int i = 0; i <= r; i++)
        {
            if (core(v[i]))
                return false;
            for (int j = 0; j < i; j++)
                if (v[i] == v[j])
                    return false;
        }

        return true;
    }

    static int[] after(int[] v, string w)
    {
        int[] y = new int[r + 1];
        for (int i = 0; i <= r; i++)
            y[i] = run(v[i], w);
        return y;
    }

    static Dictionary<int, List<int>> backEF = new Dictionary<int, List<int>>();
    static ushort[][] lastTable = new ushort[S][];
    static List<string> lasts = new List<string>();
    static ushort lookup(int s, int j)
    {
        var a = lastTable[s];
        if (a == null)
        {
            a = new ushort[lasts.Count];
            for (int i = 0; i < a.Length; i++)
                a[i] = (ushort)run(s, lasts[i]);
            lastTable[s] = a;
        }

        return a[j];
    }

    // Join the last two loops by indexing candidate preimages of the first
    // two nonpermanent tracks, of ranks 6 and 7.
    static void prepPost(int cap = 43)
    {
        if (backEF.Count > 0)
            return;
        var se = new List<int>();
        var sf = new List<int>();
        for (int i = 0; i < Ls.Count; i++)
        {
            string w = Ls[i];
            se.Clear();
            sf.Clear();
            for (int d = 1; d <= cap; d += 2)
                for (int k = 0; k < d; k++)
                {
                    int s = d * K + k, y = run(s, w);
                    if (good[0][y])
                        se.Add(s);
                    if (good[1][y])
                        sf.Add(s);
                }

            if (se.Count < 1 || sf.Count < 1)
                continue;
            int id2 = lasts.Count;
            lasts.Add(w);
            foreach (int e in se)
                foreach (int f in sf)
                {
                    int id = code(e, f);
                    if (!backEF.TryGetValue(id, out var t))
                        backEF[id] = t = new List<int>();
                    t.Add(id2);
                }
        }

        Console.WriteLine("backEF keys " + backEF.Count + " edges " + backEF.Values.Sum(l => l.Count));
    }

    static int hits = 0;
    static int limit = 8;
    static string activeC;
    static int fails = 0;
    static void answer(string w)
    {
        int sink = run((27 * K + 13), activeC.Substring(160));
        if (run(sink, w + activeC) != sink)
        {
            fails++;
            return;
        }

        if (hits++ < limit)
            Console.WriteLine("candidate suffix " + w);
    }

    static HashSet<string> processed = new HashSet<string>();
    static int pCalls;
    static long[] fcounts = new long[10];
    static void post(int[] t, int goal, string pre, bool use2 = true)
    {
        string key = goal + "=" + String.Join(",", t);
        if (!processed.Add(key))
            return;
        pCalls++;
        var L = t.Select(s => lut(s)).ToArray();
        for (int i = 0; i < Ls.Count; i++)
        {
            int e = L[0][i], f = L[1][i];
            if (good[0][e] && good[1][f])
            {
                int j = 2;
                while (j < r && good[j][L[j][i]])
                    j++;
                if (j == r && Y[L[r][i]] == goal)
                    answer(pre + Ls[i]);
            }

            if (!use2 || !backEF.TryGetValue(code(e, f), out var p))
                continue;
            int g = L[2][i], h = L[3][i], x = L[r][i];
            if (core(g) || core(h) || core(x) || g == h || g == x || h == x || g == e || g == f || h == e || h == f || x == e || x == f)
                continue;
            foreach (int b in p)
            {
                if (!good[3][lookup(h, b)] || !good[2][lookup(g, b)])
                    continue;
                string w = lasts[b];
                int j = 4;
                while (j < r && good[j][run(L[j][i], w)])
                    j++;
                fcounts[j]++;
                if (j == r && Y[run(x, w)] == goal)
                    answer(pre + Ls[i] + w);
            }
        }
    }

    static Dictionary<int, List<(int, Bridge)>> pregate = new Dictionary<int, List<(int, Bridge)>>();
    static List<(int, Bridge)> gatePre(int s, int t)
    {
        int idx = code(s, t);
        if (pregate.TryGetValue(idx, out var pre))
            return pre;
        pregate[idx] = pre = new List<(int, Bridge)>();
        if (s / K > 33 || t / K > 35)
            return pre;
        var a = lut(s);
        var b = lut(t);
        for (int i = 0; i < Ls.Count; i++)
        {
            if (!byInput.TryGetValue(code(a[i], b[i]), out var gs))
                continue;
            foreach (var z in gs)
                pre.Add((i, z));
        }

        return pre;
    }

    static int countPre = 0;
    // Choose a few additional loops to spread slopes into the bands where
    // the old gates have many preimages. These target values are heuristics.
    // The rank-one track must remain distinct from all higher tracks.
    static void enrich(int[] t, int goal, string pre, int depth = 0)
    {
        int targetX = depth == 0 ? 30 : depth == 1 ? 42 : depth == 2 ? 53 : depth == 3 ? 64 : depth == 4 ? 73 : 81;
        int sx = run(55 * K + 50, pre);
        if (core(sx) || t.Contains(sx))
            return;
        var sinktab = lut(sx);
        var l = t.Select(s => lut(s)).ToArray();
        var opts = new List<(int, int)>();
        int[] z = new int[r + 1];
        for (int i = 0; i < Ls.Count; i += 7)
        {
            for (int j = 0; j <= r; j++)
                z[j] = l[j][i];
            if (!ok(z) || core(sinktab[i]) || z.Contains((int)sinktab[i]))
                continue;
            int score = Math.Abs(z[0] / K - 8) + Math.Abs(z[1] / K - 12) + Math.Abs(z[2] / K - 17) + 2 * Math.Abs(z[3] / K - 27) + 2 * Math.Abs(z[4] / K - 28) + 2 * Math.Abs(z[5] / K - 46) + 5 * Math.Abs(z[6] / K - 67) + 4 * Math.Abs(z[7] / K - Math.Min(53, targetX - 4)) + 5 * Math.Abs(z[8] / K - Math.Min(46, targetX - 3)) + 6 * Math.Abs(z[9] / K - targetX) + Math.Abs(sinktab[i] / K - 48);
            opts.Add((score, i));
        }

        foreach (var v in opts.OrderBy(x => x.Item1).Take(2))
        {
            int idx = v.Item2;
            if (depth < 5)
                enrich(after(t, Ls[idx]), goal, pre + Ls[idx], depth + 1);
            else
                post(after(t, Ls[idx]), goal, pre + Ls[idx], true);
            if (hits >= limit)
                return;
        }

        if (++countPre % 500 == 0)
            Console.WriteLine("count " + countPre + " calls " + pCalls + " hits " + hits + " filters " + String.Join(",", fcounts));
    }

    // The selected goal (83,30) leaves the old carrier at phase zero. Bring
    // this trajectory and its intended successor down to the bridge, then
    // find loops returning every trajectory to its old gate.
    static void startLift(bool use2 = true, int cap = 500)
    {
        processed.Clear();
        pCalls = 0;
        foreach (int goal in goals.OrderBy(a => a))
        {
            if (goal != 83 * K + 30)
                continue;
            entry[r] = goal;
            var beam = new List<(int, int[], string)>();
            beam.Add((0, (int[])entry.Clone(), ""));
            for (int depth = 0; depth < 7; depth++)
            {
                var acc = new List<(int, int[], string)>();
                var seen = new HashSet<string>();
                foreach (var z in beam)
                {
                    int[] v = z.Item2;
                    if (v[r] / K <= 29 && v[r - 1] / K <= 29)
                    {
                        foreach (var(id, b)in gatePre(v[r], v[r - 1]))
                        {
                            string q = Ls[id] + b.w;
                            int[] t = after(v, q);
                            if (ok(t))
                                enrich(t, goal, z.Item3 + q);
                            if (hits >= limit || pCalls >= cap)
                                return;
                        }
                    }

                    var anc = v.Select(s => lut(s)).ToArray();
                    var opts = new List<(int, int)>();
                    int[] y = new int[r + 1];
                    for (int i = 0; i < Ls.Count; i += (depth == 0 ? 1 : 37))
                    {
                        for (int j = 0; j <= r; j++)
                            y[j] = anc[j][i];
                        if (!ok(y))
                            continue;
                        int score = 5 * Math.Abs(y[r] / K - 11) + 4 * Math.Abs(y[r - 1] / K - 13);
                        for (int j = 0; j < r - 1; j++)
                            score += Math.Abs(y[j] / K - (j * 6 + 9));
                        opts.Add((score, i));
                    }

                    foreach (var opt in opts.OrderBy(u => u.Item1).Take(depth == 0 ? 180 : 18))
                    {
                        int[] now = after(v, Ls[opt.Item2]);
                        if (seen.Add(String.Join(",", now)))
                            acc.Add((opt.Item1, now, z.Item3 + Ls[opt.Item2]));
                    }
                }

                beam = acc.OrderBy(z => z.Item1).Take(700).ToList();
                Console.WriteLine("goal " + goal + " depth " + depth + " beam " + beam.Count + " first " + (beam.Count > 0 ? String.Join(",", beam[0].Item2) : "-") + " tested " + pCalls + " hits " + hits);
            }
        }
    }

    public static void Search(string carrier, int budget)
    {
        if (!carrier.StartsWith(W) || carrier.Length != 2134 || carrier.Any(c => c != '0' && c != '1'))
            throw new ArgumentException("Expected J, the rank-14 carrier.");
        if (Ls.Count != 0)
            throw new InvalidOperationException("Use a fresh PowerShell process.");
        if (budget < 1)
            throw new ArgumentOutOfRangeException("budget");
        mk(21);
        findGates(states, 39);
        caseId = 0;
        activeC = carrier;
        prepare(activeC, new int[] { 3, 205, 313, 423, 613, 835, 1061, 1401, 1837 });
        prepPost();
        startLift(true, budget);
        Console.WriteLine("accepted " + hits + " rejected by final sink check " + fails + " calls " + pCalls);
    }
}
