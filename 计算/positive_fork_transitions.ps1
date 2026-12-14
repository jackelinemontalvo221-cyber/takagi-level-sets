# Compact transition table of the odd denominator levels and positive forks.
param([int[]]$Odds=@(49,225,961),[int]$Limit=10000000,[string]$OutFile)
$ErrorActionPreference="Stop"
Add-Type -CompilerOptions "/optimize" -TypeDefinition @'
using System;
using System.IO;
using System.Collections.Generic;
using System.Diagnostics;

public static class ForkTransitions {
    static int Gcd(int a,int b){while(b!=0){int c=a%b;a=b;b=c;}return a;}
    struct Entry {
        public int s,p,target_d,target_v,steps;
        public Entry(int d,int v){s=d;p=v;target_d=target_v=steps=0;}
    }
    // One more period at a checkpoint. A rational period of length m has
    // endpoint v+q*delta*[w]/(2^m-1) after slope increase delta.
    static bool OnRay(int q,long d,long v) {
        if (d<48) return false;
        long e=d,u=v,word=0;
        for(int m=1;m<=28;m++){
            long z=2*u-q*(e+1);
            if (z<0){e++; u+=u; word*=2;}
            else{e--; u=z; word=word*2+1;}
            if(e>d && u>v && word>0 && u-v<q*(e-d) &&
                  (u-v)*((1L<<m)-1)==q*(e-d)*word) return true;
        }
        return false;
    }
    static Entry Scan(int q,int d0,int v0,int limit) {
        Entry r=new Entry(d0,v0);
        long d=(d0==0?2:d0-1);
        long v=(d0==0?4*v0:2*v0-q*(d0+1));
        long power=1;
        while(r.steps<limit){
            if(OnRay(q,d,v)){r.target_d=-1;return r;}
            long startD=d,startV=v;
            long stop=Math.Min((long)limit,r.steps+power);
            while(r.steps<stop) {
                long cut=q*(d+1),z=2*v-cut;
                if (z>0 && d<20 && z<=q/(3<<(int)d)){
                    if (d<2)throw new Exception("low fork");
                    r.target_d=(int)d;r.target_v=(int)v;return r;
                }
                long mask=z>>63;
                v=z+(mask&cut);
                d-=1+2*mask;
                r.steps++;
                if(d==startD && v==startV) return r;
            }
            power*=2;
        }
        r.target_d=-2;
        return r;
    }
    static void Calculate(int q,int limit,BinaryWriter f) {
        var watch=Stopwatch.StartNew();
        var rows=new List<Entry>();
        if(q%2!=1 || q<3 || q>=1000000 || limit<=0 || limit>1000000000)
            throw new Exception("range");
        for (int p=1;2*p<q;p++) if(Gcd(p,q)==1)rows.Add(Scan(q,0,p,limit));
        int ordinary=rows.Count;
        for(int d=2;(3<<d)<=q;d++)
            for(int z=1+d%2;z<=q/(3<<d);z+=2)
               if(Gcd(z,q)==1)rows.Add(Scan(q,d,(q*(d+1)+z)/2,limit));
        long total=0;
        int rays=0,unknown=0,peak=0;
        if(f!=null){f.Write(q);f.Write(rows.Count);}
        foreach(var row in rows){
            if(f!=null){f.Write(row.s);f.Write(row.p);f.Write(row.target_d);f.Write(row.target_v);f.Write(row.steps);}
            total+=row.steps;
            if(row.steps>peak)peak=row.steps;
            if(row.target_d==-1)rays++;
            if(row.target_d==-2){
                if(unknown<3) Console.WriteLine("unresolved q={0} root={1},{2}",q,row.s,row.p);
                unknown++;
            }
        }
        if(f!=null)f.Flush();
        Console.WriteLine("q={0} regular={1} forks={2} total={3} longest={4} rays={5} open={6} sec={7:F2}",
                            q,ordinary,rows.Count-ordinary,total,peak,rays,unknown,watch.Elapsed.TotalSeconds);
    }
    public static void Run(int[] odds,int limit,string output) {
        BinaryWriter f=null;
        if(!string.IsNullOrEmpty(output))f=new BinaryWriter(File.Open(output,FileMode.CreateNew));
        try{foreach(int q in odds)Calculate(q,limit,f);}
        finally{if(f!=null)f.Dispose();}
    }
}
'@
[ForkTransitions]::Run($Odds,$Limit,$OutFile)
