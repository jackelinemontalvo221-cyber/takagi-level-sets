# Run in PowerShell 7. All graph and vector data are kept in memory.
param(
    [ValidateRange(8, 180)] [int] $Cap = 52,
    [ValidateRange(1, 9999)] [int] $Deficit = 69,
    [ValidateRange(1, 100000)] [int] $Steps = 3000,
    [ValidateRange(1, 12)] [int] $Workers = 3,
    [int] $CheckPower = 100
)
$ErrorActionPreference = "Stop"
Add-Type -TypeDefinition @'
using System;
using System.Collections.Generic;
using System.Diagnostics;
using System.Numerics;
using System.Threading.Tasks;

// The two single paths can be exchanged. One extra bit of information at
// the terminal records the permutation, and pairing swapped words restores
// the original order. The zero timer is unchanged by swapping.
public static class PairBound {
    const long Scale = 10000;
    static readonly Stopwatch watch = new Stopwatch();
    struct Arcs {
        public int zero, one;
        public Arcs(int left, int right) { zero = left; one = right; }
    }
    static ulong Pack(int d, int k, int e, int j, int timer) {
        int a = (d << 8) | k, b = (e << 8) | j;
        if (a > b) { int copy = a; a = b; b = copy; }
        return ((ulong)(uint)a << 24) | ((ulong)(uint)b << 8) | (byte)timer;
    }
    static void Move(ref int d, ref int k, int bit, ref int timer) {
        k = 2*k + bit;
        if (k <= d) { ++d; return; }
        k -= d+1;
        if (k == 0 && (timer == 0 || d+1 < timer)) timer = d+1;
        --d;
    }
    static ulong Child(ulong z, int bit, int cap) {
        int a = (int)(z >> 24), b = (int)((z >> 8) & 65535);
        int d = a >> 8, k = a & 255, e = b >> 8, j = b & 255;
        int g = (byte)z;
        if (bit == 1) g = 0;
        else if (g > 0 && --g == 0) return 0;
        Move(ref d, ref k, bit, ref g);
        Move(ref e, ref j, bit, ref g);
        if (d > cap || e > cap || (d == e && k == j)) return 0;
        return Pack(d, k, e, j, g);
    }
    static int Number(ulong key, List<ulong> labels, Dictionary<ulong,int> numbers) {
        if (key == 0) return 0;
        int id;
        if (numbers.TryGetValue(key, out id)) return id;
        numbers.Add(key, labels.Count);
        labels.Add(key);
        return labels.Count - 1;
    }
    static Arcs[] Reachable(int cap, out int terminal) {
        ulong root = Pack(2,1,6,5,0);
        var labels = new List<ulong>{0};
        var numbers = new Dictionary<ulong, int>();
        var rows = new List<Arcs>{new Arcs(0,0)};
        Number(Child(root, 1, cap), labels, numbers);
        for (int i=1; i<labels.Count; i++) {
            ulong key = labels[i];
            int a = Number(Child(key,0,cap),labels,numbers);
            int b = Number(Child(key,1,cap),labels,numbers);
            rows.Add(new Arcs(a,b));
        }
        terminal = numbers[root];
        return rows.ToArray();
    }
    static Arcs[] Trim(Arcs[] edges, int terminal) {
        int n = edges.Length;
        var first = new int[n+1];
        for (int i=1; i<n; i++) {
            first[edges[i].zero]++;
            first[edges[i].one]++;
        }
        for (int i=1; i<=n; i++) first[i] += first[i-1];
        var prev = new int[2*n];
        for (int i=1; i<n; i++) {
            prev[--first[edges[i].zero]] = i;
            prev[--first[edges[i].one]] = i;
        }
        var queue = new int[n];
        var id = new int[n];
        queue[0] = terminal;
        id[terminal] = -1;
        int count = 1;
        for (int i=0; i<count; i++) {
            int j = queue[i];
            for (int k=first[j]; k<first[j+1]; k++) {
                int a = prev[k];
                if (id[a] == 0) {
                    queue[count++] = a;
                    id[a] = -1;
                }
            }
        }
        if (id[1] == 0) throw new Exception("No path back");
        int size = 0;
        for (int i=1; i<n; i++) if (id[i] != 0) id[i] = ++size;
        var result = new Arcs[size+1];
        for (int i=1; i<n; i++) if (id[i] != 0) {
            result[id[i]] = new Arcs(id[edges[i].zero],id[edges[i].one]);
        }
        Console.WriteLine("Reachable {0}, live {1}, graph seconds {2:F2}",
                          n-1, size, watch.Elapsed.TotalSeconds);
        return result;
    }
    static Arcs[] Graph(int cap) {
        int terminal;
        var edges = Reachable(cap, out terminal);
        return Trim(edges, terminal);
    }
    public static void Verify(int cap, int deficit, int limit, int workers, int power) {
        watch.Restart();
        long num = 2*Scale - deficit;
        if (power <= 1 || power > 200000 ||
            BigInteger.Pow(num, power) <= (BigInteger.Pow(Scale, power) << (power-1)))
            throw new ArgumentException("Ratio too small for requested dimension");
        var graph = Graph(cap);
        GC.Collect();
        int size = graph.Length-1;
        var v = new long[size+1];
        var w = new long[size+1];
        for (int i=1; i<=size; i++) v[i] = 1L<<39;
        var maxima = new long[workers];
        var failures = new int[workers];
        var options = new ParallelOptions { MaxDegreeOfParallelism = workers };
        for (int it=1; it<=limit; it++) {
            Parallel.For(0,workers,options, part => {
                int lo = 1 + (int)((long)size*part/workers);
                int hi = 1 + (int)((long)size*(part+1)/workers);
                long peak=0;
                int bad=0;
                for (int i=lo; i<hi; i++) {
                    var pair = graph[i];
                    long weight = ((v[pair.zero]+v[pair.one])*Scale)/num;
                    if (weight < v[i]) ++bad;
                    if (weight > peak) peak=weight;
                    w[i]=weight;
                }
                maxima[part]=peak;
                failures[part]=bad;
            });
            long maximum = 0;
            int missing = 0;
            for (int t=0; t<workers; t++) {
                maximum = Math.Max(maximum,maxima[t]);
                missing += failures[t];
            }
            if (missing == 0 && v[1] > 0) {
                // Verify every inequality again, with overflow checks and no division.
                for (int i=1; i<=size; i++) {
                    var pair = graph[i];
                    checked {
                        if (v[i] < 0 || (v[pair.zero]+v[pair.one])*Scale < num*v[i])
                            throw new Exception("Inequality failed");
                    }
                }
                Console.WriteLine("CERTIFIED cap={0}, ratio={1}/{2}, step={3}, first={4}, s>{5}/{6}, seconds={7:F2}",
                                  cap,num,Scale,it,v[1],power-1,power,watch.Elapsed.TotalSeconds);
                return;
            }
            if (it%250==0)
                Console.WriteLine("Step {0}, rows still failing {1}, seconds {2:F2}", it,missing,watch.Elapsed.TotalSeconds);
            if (maximum > (1L<<45))
                for (int i=1; i<=size; i++) w[i] >>= 1;
            var old = v;
            v=w;
            w=old;
        }
        throw new Exception("Iteration budget reached without a positive certificate");
    }
}
'@ -CompilerOptions "/optimize"
[PairBound]::Verify($Cap,$Deficit,$Steps,$Workers,$CheckPower)
