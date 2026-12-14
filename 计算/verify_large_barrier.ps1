# PowerShell 7. Integers only. To repeat a shorter run, use -Height 262144.
param(
    [ValidateRange(32, 100000000)] [int] $Height = 262144,
    [ValidateSet(49,225,961)] [int] $Odd = 49,
    [ValidateRange(1, 12)] [int] $Workers = 4,
    [ValidateRange(1, 1000000000)] [int] $Limit = 20000000
)
$ErrorActionPreference = "Stop"
Add-Type -TypeDefinition @'
using System;
using System.Diagnostics;
using System.Threading.Tasks;

// All rows below are optional exact terminal certificates. Each line is
// checked by the same algebra before being used to stop a trajectory.
public static class LargeBarrier {
    struct Ray {
        public long a,c;
        public Ray(long a, long c) { this.a=a; this.c=c; }
    }
    static Ray[] Rays(int q) {
        Ray[] table;
        if (q == 49) table = new Ray[] {new Ray(7,22),new Ray(14,30),new Ray(28,32)};
        else if (q == 225) table = new Ray[] {new Ray(15,62),new Ray(30,94),new Ray(60,128),new Ray(120,136)};
        else table = new Ray[] {
            new Ray(31,158),new Ray(62,254),new Ray(124,384),new Ray(248,520),new Ray(496,544),
            new Ray(93,344),new Ray(186,502),new Ray(372,632),new Ray(744,520),new Ray(527,606),
            new Ray(155,470),new Ray(310,630),new Ray(620,640),new Ray(279,598),new Ray(558,638)
        };
        foreach (Ray root in table) {
            long a=root.a, c=root.c, drift=0;
            int period=0;
            do {
                if (a<=0 || a>=q || c<=0 || c>=25*(q-a)) throw new Exception("Invalid ray");
                int bit=2*a>q ? 1 : 0;
                long next=2*a-bit*q;
                c=2*c-bit*q-(1-2*bit)*next;
                a=next;
                drift += 1-2*bit;
                if (++period > 5) throw new Exception("Ray not periodic");
            } while (a!=root.a || c!=root.c);
            if (drift<=0) throw new Exception("Ray not outward");
        }
        return table;
    }
    static bool RayHit(Ray[] rays, long d, long v) {
        foreach (Ray r in rays) if (v==r.a*d+r.c) return true;
        return false;
    }
    static int Gcd(int a, int b) {
        while (b!=0) { int r=a%b; a=b; b=r; }
        return a;
    }
    sealed class Tally {
        public long starts, home, cycle, ray, undecided, total;
        public long maxSteps, argSteps, maxHeight, argHeight, firstUnknown;
        public void Add(Tally b) {
            starts+=b.starts; home+=b.home; cycle+=b.cycle; ray+=b.ray;
            undecided+=b.undecided; total+=b.total;
            if (maxSteps<b.maxSteps) { maxSteps=b.maxSteps; argSteps=b.argSteps; }
            if (maxHeight<b.maxHeight) { maxHeight=b.maxHeight; argHeight=b.argHeight; }
            if (firstUnknown==0) firstUnknown=b.firstUnknown;
        }
    }
    static Tally Examine(int q, long height, long lo, long hi, long limit, Ray[] rays) {
        var tally = new Tally();
        for (long seed=lo; seed<hi; seed++) {
            if (Gcd(q,(int)(seed%q))!=1) continue;
            tally.starts++;
            long d=height+1, v=2*seed, peak=d, steps=0, power=1;
            bool done=false;
            while (steps<limit) {
                if (RayHit(rays,d,v)) { tally.ray++; done=true; break; }
                long savedD=d, savedV=v;
                long stop=Math.Min(steps+power,limit);
                while (steps<stop) {
                    long cut=q*(d+1);
                    long diff=2*v-cut;
                    // diff cannot vanish since v is a unit modulo q.
                    long mask=diff>>63;
                    v=diff+(mask & cut);
                    d-=1+2*mask;
                    steps++;
                    if (d<=height) { tally.home++; done=true; break; }
                    if (d>peak) peak=d;
                    if (v==savedV && d==savedD) { tally.cycle++; done=true; break; }
                }
                if (done) break;
                power*=2;
            }
            if (!done) {
                if (tally.firstUnknown==0) tally.firstUnknown=seed;
                tally.undecided++;
            }
            if (steps>tally.maxSteps) { tally.maxSteps=steps; tally.argSteps=seed; }
            if (peak>tally.maxHeight) { tally.maxHeight=peak; tally.argHeight=seed; }
            tally.total+=steps;
        }
        return tally;
    }
    public static void Run(int q, int height, int workers, long limit) {
        var sw=Stopwatch.StartNew();
        Ray[] rays=Rays(q);
        long end=(q*((long)height+1)-1)/2+1;
        if ((decimal)end*limit>long.MaxValue)
            throw new ArgumentException("Count of steps could overflow");
        int pieces=workers*128;
        var bins = new Tally[pieces];
        int units=0;
        for (int i=0;i<q;i++) if (Gcd(q,i)==1) ++units;
        long expected=((end-1)/q)*units;
        for (int i=1;i<=(end-1)%q;i++) if (Gcd(q,i)==1) ++expected;
        var options=new ParallelOptions { MaxDegreeOfParallelism=workers };
        int complete=0;
        Parallel.For(0,pieces,options, part => {
            long lo=1+(end-1)*part/pieces, hi=1+(end-1)*(part+1)/pieces;
            bins[part]=Examine(q,height,lo,hi,limit,rays);
            int n=System.Threading.Interlocked.Increment(ref complete);
            if (n%(pieces/8)==0)
                Console.WriteLine("Completed {0}/8 chunks of the barrier in {1:F1}s",8*n/pieces,sw.Elapsed.TotalSeconds);
        });
        Tally result=new Tally();
        foreach (Tally bin in bins) result.Add(bin);
        if (result.starts!=expected || result.home+result.cycle+result.ray+result.undecided!=result.starts)
            throw new Exception("Missing or duplicate seeds");
        Console.WriteLine("q={0} H={1} limit={2} starts={3} returned={4} cycled={5} ray={6} unresolved={7}",
                          q,height,limit,result.starts,result.home,result.cycle,result.ray,result.undecided);
        Console.WriteLine("steps={0} longest={1} seed={2} maxSlope={3} seed={4} firstUnknown={5} seconds={6:F2}",
                          result.total,result.maxSteps,result.argSteps,result.maxHeight,result.argHeight,
                          result.firstUnknown,sw.Elapsed.TotalSeconds);
        if (result.undecided>0) throw new Exception("Insufficient step limit, result is partial");
    }
}
'@ -CompilerOptions "/optimize"
[LargeBarrier]::Run($Odd,$Height,$Workers,$Limit)
