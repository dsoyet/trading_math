include("E080.jl")
d051(i)=rand(Xoshiro(5110000+i),-3:3,14)
function search81(x)
    p=cumsum([0;x])
    # At most two tickets. Collect optimal one-ticket prefixes for every exit bound.
    pre=zeros(Int,13)
    tickets=NTuple{4,Int}[]
    for b=3:12
        pre[b+1]=pre[b]
        for a=0:b-3,s in (-1,1)
            v=minimum(j->s*(p[b+j]-p[a+j]),1:3)-1
            v<0 && continue
            pre[b+1]=max(pre[b+1],v)
            push!(tickets,(a,b,s,v))
        end
    end
    value(t)=t[4]+pre[max(1,t[1]-1)]
    V=maximum(value,tickets;init=0)
    V>0 || return
    # A plan which violates only G needs two tickets.
    any(t->t[1]>=5 && value(t)==V,tickets) || return
    opts=NTuple{5,Int}[]
    for t in tickets
        value(t)==V || continue
        a,b,s,v=t
        v==V && push!(opts,(a,b,s,0,0))
        for (k,w) in enumerate(tickets)
            w[2]+2<=a || break
            w[4]+v==V && push!(opts,(a,b,s,k,a-w[2]))
        end
    end
    length(opts)>=4 || return
    function descriptor(t)
        a,b,s,k,g=t
        hold=50
        dd=0
        for j=1:3,r=1:(k==0 ? 1 : 3)
            e=m=50
            for z=(k==0 ? 2 : 1):2
                u,w,d,h=z==1 ? (tickets[k][1],tickets[k][2],tickets[k][3],r) : (a,b,s,j)
                for q=u:w+1
                    e+=q==u || q>w ? -1 : 2d*x[q+h-1]
                    q<=w && (hold=min(hold,e))
                    m=max(m,e)
                    dd=max(dd,m-e)
                end
            end
        end
        l=k==0 ? b-a : tickets[k][2]-tickets[k][1]
        (hold,dd,k==0 || g>=4,min(l,b-a),max(l,b-a))
    end
    ds=descriptor.(opts)
    for L in (45,47,49),D=3:12
        any(z->z[1]<L && z[2]<=D && z[3],ds) || continue
        any(z->z[1]>=L && z[2]>D && z[3],ds) || continue
        any(z->z[1]>=L && z[2]<=D && !z[3],ds) || continue
        for lo=3:4,hi=5:10
            witness=0
            for (e,d,g,u,w) in ds
                fail=(e<L)+2(d>D)+4(!g)+8(u<lo || w>hi)
                fail==0 && (witness=0; break)
                count_ones(fail)==1 && (witness|=fail)
            end
            witness==15 && return (;L,D,lo,hi,V=2V)
        end
    end
    nothing
end
function verify81(i,L,D,lo,hi,V)
    x=d051(i)
    records=enumerate80(x,:joint;verify=true)
    book=accountbook(x,:joint)
    best=fill(-10000,16)
    ids=zeros(Int,16)
    for (k,r) in enumerate(records)
        need=50
        equity=50
        valid=true
        if r.word!="empty"
            for token in split(r.word,'|')
                a,b,s=parse.(Int,split(token,':'))
                w=only(o for o in book.items if (o.t.a,o.t.b,o.t.side)==(a,b,s))
                need=min(need,equity+w.hold)
                equity+=w.l
                valid &= lo<=b-a<=hi
            end
        end
        mask=(need>=L)+2(r.stats[5]<=D)+(r.mask&4)+8valid
        for j=0:15
            if mask&j==j && best[j+1]<r.gain
                best[j+1]=r.gain
                ids[j+1]=k
            end
        end
    end
    @assert all(==(V),best[1:15]) && best[16]<V
    [(;i,L,D,lo,hi,mask=j-1,lower=best[j],upper=best[j],status="EXACT",word=records[ids[j]].word) for j=1:16]
end
function run81()
    path=joinpath(phase3,"E081-search.csv")
    prior=isfile(path) ? rows3("E081-search.csv") : []
    if !isempty(prior) && last(prior).V>0
        r=last(prior)
        write3("E081.csv",verify81(r.i,r.L,r.D,r.lo,r.hi,r.V))
        return
    end
    for i=(isempty(prior) ? 1 : last(prior).i+1):1000000
        i%100==1 && now()>=limit3 && return
        z=search81(d051(i))
        if !isnothing(z)
            rows=verify81(i,z...)
            checkpoint3(path,(;i,z...))
            write3("E081.csv",rows)
            return
        end
        i%10000==0 && checkpoint3(path,(;i,L=0,D=0,lo=0,hi=0,V=0))
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && run81()
