# List all positive states whose unique interior path reaches (2,74)
# before exceeding Cap. No negative inference is made at a cut edge.
param(
    [ValidateRange(2,2000000)] [int] $Cap = 4096,
    [string] $OutFile,
    [switch] $Full
)
$ErrorActionPreference = 'Stop'
Add-Type -TypeDefinition @'
using System;
using System.IO;
using System.Collections.Generic;
using System.Diagnostics;

public static class GateTree49 {
    struct Entry {
        public int d, v;
        public Entry(int height, int value) { d=height; v=value; }
    }
    static bool IsRoot(int d, int v) {
        return d==2 && v==74;
    }
    public static void Run(int cap, string output, bool full) {
        var timer = Stopwatch.StartNew();
        int[] hist = new int[(cap+1)*98];
        long count=0;
        long boundary=0;
        var pending = new Stack<Entry>();
        pending.Push(new Entry(2,74));
        while (pending.Count>0) {
            Entry z = pending.Pop();
            int d = z.d, v = z.v;
            while (true) {
                hist[d*98+(v%98)]++;
                count++;
                // Each state has just one positive interior successor. Its
                // distance to the root is unique when the root is not revisited.
                bool down = d>1 && (v&1)==0;
                bool up = ((d^v)&1)==0;
                int parentV = (v+49*(d+2))/2;
                if (up && d==cap) { ++boundary; up=false; }
                if (up && IsRoot(d+1,parentV)) up=false;
                if (down && IsRoot(d-1,v/2)) down=false;
                if (down) {
                    if (up) pending.Push(new Entry(d+1,parentV));
                    --d;
                    v /= 2;
                } else if (up) {
                    ++d;
                    v = parentV;
                } else break;
            }
        }
        long total=0;
        for (int d=1;d<=cap;d++) {
            for (int k=0;k<98;k++) {
                int c=hist[98*d+k];
                if (c==0) continue;
                int a=k%7;
                if ((a!=1 && a!=2 && a!=4) || c > (49*d-1-k)/98+1)
                    throw new Exception("Invalid residue or multiplicity");
                total+=c;
            }
        }
        if (total!=count) throw new Exception("Failed sum check");
        Console.WriteLine("cap={0} visited={1} cut={2} seconds={3:F2}",cap,count,boundary,timer.Elapsed.TotalSeconds);
        if (output!=null && output.Length>0) {
            using (var f=new BinaryWriter(File.Open(output,FileMode.CreateNew))) {
                f.Write(cap);
                f.Write(count);
                f.Write(boundary);
                if (full) {
                    foreach (int value in hist) f.Write(value);
                    return;
                }
                // Bin the penultimate ballot height j. For each parity of h
                // store the sum of j times both admissible final-step counts.
                // Bin widths grow by at most 1/128 of their left endpoint.
                for (int lo=1; lo<cap;) {
                    int hi=Math.Min(cap-1,lo+lo/128);
                    f.Write(lo);
                    f.Write(hi);
                    for (int parity=0;parity<=1;parity++) {
                        for (int a=1;a<49;a++) {
                            if (a%7!=1 && a%7!=2 && a%7!=4) continue;
                            long weighted=0;
                            int odd=a%2==1 ? a : a+49;
                            int other=parity==0 ? odd : (a%2==0 ? a : a+49);
                            for (int j=lo+((lo+parity+1)&1);j<=hi;j+=2) {
                                int c=hist[(j+1)*98+odd]+hist[(j-1)*98+other];
                                weighted+=(long)j*c;
                            }
                            f.Write(weighted);
                        }
                    }
                    lo=hi+1;
                }
            }
        }
    }
}
'@ -CompilerOptions "/optimize"
[GateTree49]::Run($Cap,$OutFile,[bool]$Full)
