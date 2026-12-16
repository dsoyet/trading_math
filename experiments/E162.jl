include("summary160.jl")
function adjust162(q,r)
    w=collect(q)
    hybrid=true
    i=1
    while i<=5
        if q[i]==0
            i+=1
            continue
        end
        j=i+1
        seen=false
        while j<=5 && q[i]*q[j]>0
            if abs(q[j])>abs(q[j-1])
                abs(q[i])==2 && (hybrid=false)
                if !seen && q[i]*sum(@view r[i+1:j])<0
                    w[i:j-1].=q[j]
                end
                seen=true
            end
            j+=1
        end
        i=j
    end
    hybrid,Tuple(w)
end
function output162(data)
    io=IOBuffer()
    println(io,"id,model,equity,peak,A,B,C,D,L,H,direct")
    for (id,r) in enumerate(library160())
        xs=filter(x->x.id==id && x.n==5 && x.cap==2,data)
        best=zeros(Int,length(xs))
        move=fill(-1,length(xs))
        for q in Iterators.product(ntuple(_->-2:2,5)...)
            g,a,b=cash160(q,r,0,1,0)
            g>0 || continue
            hybrid,w=adjust162(q,r)
            tryshift=w!=q && mask160(q,r)&1==0 && mask160(w,r)&2==0
            gw,aw,bw=cash160(w,r,0,1,0)
            for (j,x) in enumerate(xs)
                e,m=x.equity,x.peak
                (x.model==:P ? e>=max(4*m÷5+a,b) : e>=4+a) || continue
                hybrid && (best[j]=max(best[j],g))
                if tryshift && x.C==g>x.D && (x.model==:P ? e>=max(4*m÷5+aw,bw) : e>=4+aw)
                    move[j]=max(move[j],gw)
                end
            end
        end
        for (j,x) in enumerate(xs)
            @assert max(x.B,x.C)<=best[j]<=x.A && move[j]<=x.L
            println(io,join((id,x.model,x.equity,x.peak,x.A,x.B,x.C,x.D,x.L,best[j],move[j]),","))
        end
    end
    String(take!(io))
end
if abspath(PROGRAM_FILE)==@__FILE__
    write(joinpath(@__DIR__,"../results/E162.csv"),output162(rows160(read160("E160"))))
end
