include("E083.jl")
function replay83(r,x)
    @assert r.lower==r.upper>=0 && r.status=="EXACT"
    if r.lower==0
        @assert r.word=="empty" && r.count==0
        return
    end
    @assert r.traded==1 && r.count>=1
    B=Dict(50=>50)
    last=-10
    dd=occ=0
    p=cumsum([200-x[1];x])
    tickets=split(r.word,'|')
    for w in tickets
        a,b,d=parse.(Int,split(w,':'))
        @assert 0<=a<=b-3<=61 && abs(d)==1 && a-last>=2+2r.g
        last=b
        occ+=b-a
        next=Dict{Int,Int}()
        for (start,peak) in B,i=-1:1,j=-1:1
            i!=j && r.kind=="joint" && continue
            len=b+j-a-i
            @assert r.H&1==0 || len>=4
            @assert r.H&2==0 || len<=9
            e=start
            m=peak
            for t=a+i:b+j+1
                e+=t==a+i || t>b+j ? -1 : 2d*x[t+1]
                m=max(m,e)
                dd=max(dd,m-e)
                @assert r.D!=1 || dd<=5
                @assert r.D!=2 || 10e>=9m
                if t<=b+j
                    @assert r.L!=1 || e>=47
                    @assert r.L!=2 || 200e>=47p[t+2]
                end
            end
            next[e]=max(m,get(next,e,50))
        end
        B=next
    end
    @assert minimum(keys(B))==r.lower+50
    @assert r.minN<=length(tickets)<=r.maxN && r.minA<=occ<=r.maxA && r.minDD<=dd<=r.maxDD
end
function summary83()
    raw=rows3("E083.csv")
    @assert length(raw)==6912
    outrows=NamedTuple[]
    for ((i,side,kind),rr) in groups3(z->(z.i,z.side,z.kind),raw)
        x=d053(i,side)
        by=Dict((r.g,r.H,r.L,r.D)=>r for r in rr)
        @assert length(by)==72
        for r in rr
            replay83(r,x)
            (;g,H,L,D)=r
            for k in ((0,H,L,D),(g,H&1,L,D),(g,H&2,L,D),(g,H,0,D),(g,H,L,0),(g,H,L,D==2 ? 1 : D))
                u=by[k]
                if D==2 && k==(g,H,L,1)
                    @assert u.lower<=r.lower && u.traded<=r.traded
                else
                    @assert u.lower>=r.lower && u.traded>=r.traded
                    u.lower==r.lower && @assert u.count>=r.count
                end
            end
            @assert (by[0,H,L,D].lower>0)==(r.lower>0) && by[0,H,L,D].traded==r.traded
        end
        for D=0:2,g=0:1,H=0:1
            b=by[g,H,2,D]
            s=by[g,H+2,2,D]
            f=by[g,H+2,1,D]
            push!(outrows,(;i,side,kind,D,g,H,base=b.lower,capped=s.lower,fixed=f.lower,
                eligible=s.traded,eligibleF=f.traded,dd0=b.minDD,dd1=s.minDD,
                minN=s.minN,maxN=s.maxN,minA=s.minA,maxA=s.maxA,count=s.count))
        end
    end
    write3("E083-summary.csv",outrows)
    for (k,rs) in groups3(r->(r.kind,r.i>12),outrows)
        println(k," ",[count(f,rs) for f in (r->r.capped>0,r->r.capped>0 && r.dd1>r.dd0,
            r->r.capped>0 && r.dd1<r.dd0,r->r.fixed>r.capped,r->r.fixed<r.capped,
            r->r.eligibleF!=r.eligible,r->(r.fixed>0)!=(r.capped>0))])
        for D=1:2
            qs=filter(r->r.g==r.H==1 && r.D==D,rs)
            println(D," ",[sum(f,qs) for f in (r->r.capped,r->r.base,r->r.fixed,r->r.capped>0,r->r.minN>=2,r->r.minA>=32,r->r.maxA<32 && r.capped>0)])
        end
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && summary83()
