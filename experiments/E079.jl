include("phase3.jl")
include("read3.jl")
function project79(t,h)
    good=[Int[] for j=1:3]
    for row in split(t.classes,'|')
        a,v...=parse.(Int,split(row,':'))
        for (j,w) in enumerate((t.A,t.B,t.C))
            100v[j]>=h*w && push!(good[j],a-1)
        end
    end
    tag(a,m)=(m&4==0 ? 0 : a÷4,m&2==0 ? 0 : (a÷2)%2,m&1==0 ? 0 : a%2)
    bad=[isempty(intersect([Set(tag(a,m) for a in g) for g in good]...)) for m=0:7]
    @assert !bad[1]
    minimal=0
    for m=1:7
        prev=any(k->k&m==k && bad[k+1],0:m-1)
        @assert !prev || bad[m+1]
        bad[m+1] && !prev && (minimal+=1<<m)
    end
    fail(s)=100*(//)(parse.(Int,split(s,"//"))...)<h
    @assert bad[8]==fail(t.rt)<=fail(t.r)
    (;t.i,t.side,t.risk,h,mask=sum(1<<m for m=0:7 if bad[m+1];init=0),minimal,plan=Int(fail(t.r)))
end
function results79()
    base=rows3("E078.csv")
    ok=Set((z.i,z.side) for z in base if z.risk==1 && z.C>0)
    data=[project79(t,h) for t in base if (t.i,t.side) in ok for h in (100,95)]
    for (key,g) in groups3(z->(z.h,z.risk,1+(z.i>32)),data)
        println(key," ",length(g)," ",[count(t->t.mask & (1<<k)!=0,g) for k in (4,2,1,6,5,3,7)]," joint ",count(t->t.mask>0 && t.mask&22==0,g)," plan ",sum(t.plan for t in g))
    end
    data
end
abspath(PROGRAM_FILE)==(@__FILE__) && now()<limit3 && write3("E079.csv",results79())
