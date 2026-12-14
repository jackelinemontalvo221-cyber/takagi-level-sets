# Enumerate every first positive fork, then its positive interior predecessors.
# Heights cut here are reported only as open, never inferred to be infinite.
param(
    [int]$First=3,[int]$Last=4095,[int]$Cap=16384,
    [int]$Workers=4,[string]$OutFile,[string]$FilterRays
)
$ErrorActionPreference="Stop"
Add-Type -CompilerOptions "/optimize" -TypeDefinition @'
using System;
using System.Text;
using System.IO;
using System.Diagnostics;
using System.Threading.Tasks;
using System.Collections.Generic;

public static class FirstForkForest {
    struct Node {
        public int d;
        public long v;
        public Node(int slope,long value){d=slope;v=value;}
    }
    static HashSet<int> selected=new HashSet<int>();
    static HashSet<long> omit=new HashSet<long>();
    static long Key(int q,int d,int v){ return ((long)q<<32)|((long)d<<25)|(long)(uint)v; }
    public static void Filter(string path){
        if (string.IsNullOrEmpty(path))return;
        foreach(string line in File.ReadLines(path)){
            if(line.StartsWith("q,"))continue;
            string[] a=line.Split(',');
            int q=int.Parse(a[0]);
            selected.Add(q);
            if(int.Parse(a[4])>0)omit.Add(Key(q,int.Parse(a[1]),int.Parse(a[2])));
        }
        if(selected.Count!=17 || omit.Count==0)throw new Exception("Bad ray file");
    }
    static int Gcd(int a,int b) {
        while (b!=0) { int m=a%b; a=b; b=m; }
        return a;
    }
    static bool IsFork(int q,int d,long v) {
        if (d<2 || d>=20) return false;
        long z=2*v-(long)q*(d+1);
        return z>0 && z<=q/(3<<d);
    }
    static string Inspect(int q,int cap) {
        int top=0,starts=0;
        long total=0;
        int rootD=0,rootV=0;
        var pending=new Stack<Node>();
        for(int j=2; (3<<j)<=q; ++j) {
            for (int u=1+j%2;u<=q/(3<<j);u+=2) {
                if (Gcd(u,q)!=1) continue;
                int r=(q*(j+1)+u)/2;
                if (!IsFork(q,j,r)) throw new Exception("seed");
                if (omit.Count>0 && omit.Contains(Key(q,j,r)))continue;
                ++starts;
                pending.Push(new Node(j,r));
                while(pending.Count>0){
                    Node node=pending.Pop();
                    int d=node.d; long v=node.v;
                    while(true) {
                        ++total;
                        if(d>top) {top=d;rootD=j;rootV=r;}
                        bool down=d>1 && (v&1)==0;
                        bool up=((v^d)&1)==0;
                        long a=v>>1,b=(v+(long)q*(d+2))>>1;
                        if (down && d<21 && IsFork(q,d-1,a)) down=false;
                        if (up && d<20 && IsFork(q,d+1,b)) up=false;
                        if (up && d==cap)
                            return q+",open,"+starts+","+total+","+top+","+rootD+","+rootV;
                        if (down){
                            if(up) pending.Push(new Node(d+1,b));
                            d--; v=a;
                        }
                        else if(up){d++; v=b;}
                        else break;
                    }
                }
            }
        }
        return q+",closed,"+starts+","+total+","+top+","+rootD+","+rootV;
    }
    public static void Run(int first,int last,int cap,int workers,string output){
        if (first<3 || last<first || last>1000000 || first%2==0 || last%2==0 ||
            cap<32 || cap>1000000 || workers<1 || workers>16) throw new ArgumentException("bad range");
        var watch=Stopwatch.StartNew();
        int open=0, best=0,arg=0;
        long count=0;
        StreamWriter file=null;
        if(!string.IsNullOrEmpty(output))file=new StreamWriter(File.Open(output,FileMode.CreateNew),new UTF8Encoding(false));
        try{
          if(file!=null)file.WriteLine("q,status,roots_scanned,visited,max_d,root_d,root_v");
          for(int lo=first;lo<=last;lo+=1024){
            var rows=new string[Math.Min(512,(last-lo+2)/2)];
            Parallel.For(0,rows.Length,new ParallelOptions{MaxDegreeOfParallelism=workers},
                        i=>{int q=lo+2*i;if(selected.Count==0||selected.Contains(q))rows[i]=Inspect(q,cap);});
            foreach(string row in rows){
                if(row==null)continue;
                if(file!=null) file.WriteLine(row);
                var values=row.Split(',');
                int q=int.Parse(values[0]);
                if(values[1]=="open"){open++;Console.WriteLine(row);}
                else if(int.Parse(values[4])>best){best=int.Parse(values[4]);arg=q;}
                count+=long.Parse(values[3]);
            }
            if(file!=null)file.Flush();
            if((lo-first)%8192==0 || lo+1024>last)
               Console.WriteLine("through={0} open={1} max={2} at={3} visited={4} seconds={5:F2}",
                                 lo+2*rows.Length-2,open,best,arg,count,watch.Elapsed.TotalSeconds);
          }
        }finally{if(file!=null)file.Dispose();}
    }
}
'@
[FirstForkForest]::Filter($FilterRays)
[FirstForkForest]::Run($First,$Last,$Cap,$Workers,$OutFile)
