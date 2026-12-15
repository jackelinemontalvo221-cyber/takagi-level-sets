// Exact counts for balanced Takagi words. Build with a 64-bit C# compiler.
// Positive paths fold the signs. Each completed excursion doubles the
// weight. Keep both total weight and largest return count at every state.
using System;
using System.Collections.Generic;
using System.IO;
using System.Threading.Tasks;
using System.Diagnostics;
using System.Text;

public static class Spectrum {
    public struct Item {
        public int d,k,r;
        public long w;
        public Item(int a,int b,int c,long z) {d=a;k=b;r=c;w=z;}
    }
    sealed class Bag : IEquatable<Bag> {
        public readonly Item[] x;
        readonly int hash;
        public Bag(Item[] xs,int n) {
            x=new Item[n]; Array.Copy(xs,x,n);
            unchecked {
                int h=12347;
                for(int i=0;i<n;++i) {
                    Item a=x[i];
                    h=1000003*h+(a.d*2048+a.k*32+a.r);
                    h=1000003*h+(int)a.w;
                }
                hash=h;
            }
        }
        public override int GetHashCode(){return hash;}
        public bool Equals(Bag b) {
            if (b==null || x.Length!=b.x.Length) return false;
            for(int i=0;i<x.Length;++i){
                Item a=x[i],z=b.x[i];
                if(a.d!=z.d||a.k!=z.k||a.r!=z.r||a.w!=z.w) return false;
            }
            return true;
        }
        public override bool Equals(object b){return Equals(b as Bag);}
    }
    static void Add(Dictionary<Bag,long> dst, Bag b,long f) {
        long v; dst.TryGetValue(b,out v);dst[b]=v+f;
    }
    // The only pruning tests are integer range and time to return.
    static Bag Step(Bag q,int bit,int left,Item[] scratch){
        int s=0;
        foreach(Item a in q.x){
            int d=a.d,h=2*a.k+bit;
            for(int b=0;b<=(d==0?0:1);++b) {
                int e=d+1-2*b, j=h-(d+1)*b;
                if(j<0||j>e||e>left)continue;
                long w=a.w*(e==0?2:1); int r=a.r+(e==0?1:0);
                int i=0;
                while(i<s && (scratch[i].d<e || (scratch[i].d==e&&scratch[i].k<j)))++i;
                if(i<s&&scratch[i].d==e&&scratch[i].k==j){
                    scratch[i].w+=w;
                    scratch[i].r=Math.Max(scratch[i].r,r);
                } else {
                    for(int l=s;l>i;--l)scratch[l]=scratch[l-1];
                    scratch[i]=new Item(e,j,r,w);++s;
                }
            }
        }
        return s==0?null:new Bag(scratch,s);
    }
    static Dictionary<Bag,long> Advance(Dictionary<Bag,long> m,int len,int n){
        var next=new Dictionary<Bag,long>();var tmp=new Item[(2*n+2)*(2*n+2)];
        foreach(var p in m){
            for(int z=0;z<=1;++z){
                Bag b=Step(p.Key,z,2*n-len,tmp);
                if(b!=null) Add(next,b,p.Value);
            }
        }
        return next;
    }
    // Enumerate second halves independently using horizontal bits.
    static void Tail(int m,int d,int c,int r,List<long> acc){
        if(m==0){acc.Add(((long)c<<6)+r);return;}
        if(d<m)Tail(m-1,d+1,2*c,r,acc);
        if(d>0)Tail(m-1,d-1,2*c+d+1,r+(d==1?1:0),acc);
    }
    public struct Row {
        public int j,r;
        public long w;
        public Row(int a,int b,long c){j=a;r=b;w=c;}
    }
    static Row[][] tails;
    static Row[][] hist;
    static int slots;
    static void Prepare(int bits) {
        int b=bits;
        int[] index=new int[1<<(b-1)];slots=0;
        tails=new Row[(b+1)*64][];hist=new Row[tails.Length][];
        for(int d=b%2;d<=b;d+=2) {
            var words=new List<long>();
            Tail(b,d,0,0,words);words.Sort();
            int p=0;
            for(int k=0;k<=d;++k){
                var rows=new List<Row>();var counts=new Dictionary<long,long>();
                while(p<words.Count&&(words[p]>>(6+b))==k){
                    int c=(int)(words[p]>>6);long w=0;int r=0;
                    while(p<words.Count&&(words[p]>>6)==c){
                        r=(int)(words[p++]&63); w+=1L<<r;
                    }
                    // Last horizontal bit is 1 at slope 1.
                    if((c&1)!=0)throw new Exception("odd suffix");
                    int lo=(c&((1<<b)-1))>>1;
                    if(index[lo]==0) index[lo]=++slots;
                    rows.Add(new Row(index[lo],r,w));Inc(counts,(w<<6)+r,1);
                }
                int g=64*d+k;
                tails[g]=rows.ToArray();
                var h=new List<Row>();
                foreach(var a in counts) h.Add(new Row((int)a.Value,(int)(a.Key&63),a.Key>>6));
                hist[g]=h.ToArray();
            }
            if(p!=words.Count) throw new Exception("range");
        }
    }
    static void Inc(Dictionary<long,long> m,long k,long count){
        long n;m.TryGetValue(k,out n);m[k]=n+count;
    }
    // Fill a sparse array indexed by the ACTUAL remaining vertical digits.
    sealed class Work {
        long[] w=new long[slots+1];
        int[] high=new int[slots+1],used=new int[slots+1];
        public Dictionary<long,long> totals=new Dictionary<long,long>();
        public long op=0;
        public void Eval(Bag b,long f){
            int size=0;
            if(b.x.Length==1){
                Item a=b.x[0]; int g=a.d*64+a.k;
                foreach(Row z in hist[g])Inc(totals,((a.w*z.w)<<6)+a.r+z.r,f*z.j);
                return;
            }
            foreach(Item a in b.x) {
                Row[] rows=tails[64*a.d+a.k];
                op+=rows.Length;
                foreach(Row z in rows) {
                    int j=z.j;
                    long v=w[j];
                    if(v==0)used[size++]=j;
                    w[j]=v+a.w*z.w;
                    if(high[j]<a.r+z.r)high[j]=a.r+z.r;
                }
            }
            for(int t=0;t<size;++t){
                int j=used[t];Inc(totals,(w[j]<<6)+high[j],f);
                w[j]=0;high[j]=0;
            }
        }
    }
    static long Choose(int n,int k){
        long x=1;
        for(int i=1;i<=k;++i)x=x*(n-i+1)/i;
        return x;
    }
    static void Run(int n,int bits,int jobs,string dir) {
        var sw=Stopwatch.StartNew();
        int front=2*n-bits;
        Prepare(bits);
        var m =new Dictionary<Bag,long>();
        Add(m,new Bag(new[]{new Item(0,0,0,1L)},1),1);
        for(int len=1;len<=front;++len) m=Advance(m,len,n);
        var sorted=new List<KeyValuePair<Bag,long>>(m);m=null;
        GC.Collect();
        Console.WriteLine("n={0} split={1}+{2} prefix states={3} slots={4} heap MiB={5} setup={6:F2}s",
            n,front,bits,sorted.Count,slots,GC.GetTotalMemory(false)/(1<<20),sw.Elapsed.TotalSeconds);
        var counts=new Dictionary<long,long>();long iter=0;
        Parallel.For(0,jobs,new ParallelOptions{MaxDegreeOfParallelism=jobs},job=>{
            Work w=new Work();
            for(int i=job;i<sorted.Count;i+=jobs){
                var p=sorted[i];w.Eval(p.Key,p.Value);
            }
            lock(counts){
                foreach(var v in w.totals) Inc(counts,v.Key,v.Value);
                iter+=w.op;
            }
        });
        long total=0, all=0,big=0; var keys=new List<long>(counts.Keys);keys.Sort();
        StringBuilder s=new StringBuilder("weight\treturns\theights\n");
        foreach(long key in keys){
            long w=key>>6,r=key&63,f=counts[key];
            if(w<(1L<<(int)r)||r<1||r>n||w>(1L<<n)||f<=0)throw new Exception("bad entry");
            s.AppendFormat("{0}\t{1}\t{2}\n",w,r,f);
            big=Math.Max(w,big);
            total=checked(total+w*f);all+=f;
        }
        if(total!=Choose(2*n,n)||big!=(1L<<n))throw new Exception("check failed");
        string name=Path.Combine(dir,"n"+n.ToString("00")+".tsv");
        string contents=s.ToString();
        if(File.Exists(name)){
            if(File.ReadAllText(name)!=contents)throw new Exception("replication mismatch "+name);
        }else File.WriteAllText(name,contents,new UTF8Encoding(false));
        Console.WriteLine("n={0} visits={1} heights={2} words={3} bins={4} total={5:F2}s",
            n,iter,all,total,keys.Count,sw.Elapsed.TotalSeconds);
    }
    public static void Main(string[] args) {
        if(args.Length!=5)throw new Exception("first last front-limit threads output-directory");
        int lo=int.Parse(args[0]),hi=int.Parse(args[1]),maxFront=int.Parse(args[2]),jobs=int.Parse(args[3]);
        if(lo<1||hi>27||lo>hi||jobs<1||jobs>8||maxFront<0||maxFront>28)throw new Exception("parameters");
        Directory.CreateDirectory(args[4]);
        for(int n=lo;n<=hi;n++){
            int split=Math.Min(maxFront,2*n-1);
            // Limit suffix shifts and integer sizes.
            int b=2*n-split;
            if(b>26)throw new Exception("use a larger front-limit");
            Run(n,b,jobs,args[4]);
        }
    }
}
