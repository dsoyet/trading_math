isdefined(@__MODULE__, :study163) || include("E163.jl")
function study166(i)
    r=path163(i)
    ext=long166(i)
    b=book163(r)
    bands=bands163(r,b)
    total=fill(inf163,length(b.plans))
    accounts=(1,2,3,4,10,6,7,8)
    choices=[findfirst(==((m,4)),configs163) for m in modes163[1:6]]
    frozen=ones(Int,6,length(accounts))
    base=zeros(Int,size(frozen))
    hold=similar(base)
    limits=fill(-1,6,6,length(accounts),7)
    wins=zeros(Int,3,length(accounts),7)
    checkpoints=Dict{Int,NTuple{6,Int}}()
    function visit(s,k,h)
        # Collapse once per tag; nonpositive candidates cannot meet any tested goal.
        best=zeros(Int,72,length(accounts))
        @inbounds for j in eachindex(s)
            x=s[j]
            x.g<=0 && continue
            t=b.tags[j]+1
            for (a,idx) in enumerate(accounts)
                x.g>best[t,a] && good163(x,accounts163[idx]) && (best[t,a]=x.g)
            end
        end
        vals=zeros(Int,6,length(accounts))
        for (a,idx) in enumerate(accounts), (l,c) in enumerate(choices)
            v=maximum(best[t,a] for t in allowedtags163[c])
            vals[l,a]=v
            pf=s[frozen[l,a]]
            f=good163(pf,accounts163[idx]) ? pf.g : 0
            @assert v>=f
            for (q,target) in enumerate((1,max(1,cld(base[l,a],2)),max(1,cld(base[1,a],2))))
                v>=target && (limits[q,l,a,h]=k)
                f>=target && (limits[q+3,l,a,h]=k)
            end
        end
        for a in eachindex(accounts)
            if vals[3,a]>vals[2,a]
                wins[1,a,h]==0 && (wins[1,a,h]=k+1)
                wins[2,a,h]=k+1
                wins[3,a,h]+=1
            end
        end
        if h==1 && k in (256,512,1024,2048)
            checkpoints[k]=Tuple(vals[:,1])
        end
    end
    for k in 0:2048
        joint163!(total,ext,b,k,k,2048)
        if k==0
            ids,_=select163(b,total,0)
            frozen.=ids[choices,collect(accounts)]
            base.=map(j->total[j].g,frozen)
            hold.=map(j->medianhold163(b,j),frozen)
        end
        visit(total,k,1)
        if k<=64
            menu=menus163(bands,k)
            for h in 2:7
                visit(local163(b,menu,kinds163[h]),k,h)
            end
        end
        if k>=64 && all(x->x.g<=0,total)
            break
        end
    end
    io=IOBuffer()
    for h in 1:7,(a,idx) in enumerate(accounts),l in 1:6
        ck=ntuple(t->h==1 && a==1 ? get(checkpoints,128<<t,ntuple(_->0,6))[l] : -1,4)
        println(io,join((i,kinds163[h],accounts163[idx]...,modes163[l],base[l,a],hold[l,a],limits[:,l,a,h]...,ck...,wins[1,a,h]-1,wins[2,a,h]-1,wins[3,a,h]),","))
    end
    String(take!(io))
end
function batch166()
    out=fill("",24)
    Threads.@threads for i in eachindex(out)
        out[i]=study166(i)
    end
    "path,kind,account,e,m,mode,base,hold,positive,ownHalf,Ahalf,fPositive,fOwnHalf,fAhalf,v256,v512,v1024,v2048,firstC,lastC,countC\n"*join(out)
end
if abspath(PROGRAM_FILE)==@__FILE__
    write(joinpath(@__DIR__,"../results/E166.csv"),batch166())
end
