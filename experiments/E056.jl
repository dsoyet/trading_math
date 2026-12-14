include("phase3.jl")
include("read3.jl")
include("../src/ticketclock.jl")
function direct56(x,E,c)
    # All nominal sequences including zero gaps. Reject any possible conflict explicitly.
    best=zeros(5)
    count=Ref(0)
    seq=Tuple{Int,Int,Int}[]
    function visit(t)
        count[]+=1
        lastcost=fill(Inf,3,2)
        for shifts in Iterators.product(ntuple(_->E,length(seq))...)
            normal=[d*sum(x[a+u+2:b+v+1])-2c for ((a,b,d),(u,v)) in zip(seq,shifts)]
            for mask=0:2^length(seq)-1
                k=count_ones(mask)
                k>2 && continue
                for mode=1:2
                    cash=0.
                    for (i,z) in enumerate(normal)
                        cash+=(mask>>(i-1))&1==0 ? z : mode==1 ? 0. : -z-4c
                    end
                    for cap=k:2
                        lastcost[cap+1,mode]=min(lastcost[cap+1,mode],cash)
                    end
                end
            end
        end
        best.=max.(best,[lastcost[1,1],lastcost[2,1],lastcost[2,2],lastcost[3,1],lastcost[3,2]])
        for a=t:3,b=a+1:4,d in (-1,1)
            all(a+u<b+v for (u,v) in E) || continue
            if !isempty(seq)
                all(last(seq)[2]+v<=a+w for (_,v) in E for (w,_) in E) || continue
            end
            push!(seq,(a,b,d))
            visit(b)
            pop!(seq)
        end
    end
    visit(0)
    best,count[]
end
function run56()
    rows=NamedTuple[]
    for i=1:128
        seed=i<=64 ? 0 : 3410000+i-64
        x=seed==0 ? [2*((i-1)>>j & 1)-1 for j=0:5] : rand(Xoshiro(seed),-3:3,6)
        for kind in timings
            now()<limit3 || return
            E=timing(1,kind)
            B=ticketbook(x,1,E,.25)
            values,count=direct56(x,E,.25)
            for (j,(k,mode)) in enumerate(((0,:miss),(1,:miss),(1,:flip),(2,:miss),(2,:flip)))
                st=@elapsed z=ticketsolve(B,k,mode)
                @assert values[j]==z.v==z.upper
                push!(rows,(;i,seed,tape=join(x,':'),kind,k,mode,count,v=z.v,upper=values[j],z.theta,sec=st,plan=ticketword(z.ts)))
            end
        end
    end
    write3("E056.csv",rows)
end
run56()
