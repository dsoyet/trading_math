include("E157.jl")
const states158=vcat([(5s,5s,5s) for s in budgets],
    [(5s,5s+4,5s+5) for s in budgets],[(5,10,10),(5,20,20),(5,40,40),(5,36,40),(5,32,40)])
const specs158=((0,1,1),(1,1,1),(0,2,1),(0,1,0))
const rules158=(labels...,"smallFirst")
const cuts158=(100,99,95)
# Same opportunity clock and delays as E156. Maximize on each side independently.
function endpoint158(r,C,E,M,mode,cap)
    peak=base=0
    for i in 1:4,j in i+1:5,q in 1:cap
        g=typemax(Int)
        ok=true
        safe=true
        for d in 0:1
            e=E
            m=M
            for t in i+d*(mode==1):j+d*(mode==2)
                e+=q*r[t+1]
                m=max(e,m)
                ok &= 5e>=4m
                safe &= 5e>=4C
            end
            g=min(g,e-E)
        end
        ok && (peak=max(peak,g))
        safe && (base=max(base,g))
    end
    peak,base
end
# Worst realized percentage, including drawdown at the observation time.
function draw158(q,r,E,M)
    num,den=M-E,M
    for k in 0:2
        e,m=E,M
        for i in 1:5
            e+=q[i]*r[i+k]
            m=max(m,e)
            (m-e)*den>num*m && ((num,den)=(m-e,m))
        end
    end
    num//den
end
function pair158(r,spec=first(specs158))
    c,h,K=spec
    full=spec==first(specs158)
    n=length(states158)
    v=zeros(Int,13,2,n)
    risk=fill(1//1,3,2,n)
    U=0
    plans=Tuple{NTuple{5,Int},Int,Int,Int}[]
    for q in Iterators.product(ntuple(_->-2:h:2,5)...)
        p=profile(q,r,c,K)
        p.g<=0 && continue
        U=max(U,p.g)
        mask=flags(q,r)
        abs(q[findfirst(!iszero,q)])==2 && (mask|=2048)
        full && push!(plans,(q,p.g,p.a,p.b))
        for (j,(C,E,M)) in enumerate(states158)
            for z in 1:2
                5p.a<=5*E - 4*(z==1 ? M : C) || continue
                z==1 && p.b>E && continue
                v[1,z,j]=max(v[1,z,j],p.g)
                if full
                    for t in 1:12
                        mask & (1<<(t-1))==0 && (v[t+1,z,j]=max(v[t+1,z,j],p.g))
                    end
                elseif mask&32==0
                    v[7,z,j]=max(v[7,z,j],p.g)
                end
            end
        end
    end
    if full
        for (j,(C,E,M)) in enumerate(states158)
            for z in 1:2
                v[1,z,j]==0 && (risk[:,z,j].=(M-E)//M)
            end
            for (q,g,a,b) in plans
                100g>=95v[1,1,j] && 5a<=5*E - 4C || continue
                dd=draw158(q,r,E,M)
                @assert (dd<=1//5)==(5a<=5*E - 4M && b<=E)
                for z in 1:2
                    z==1 && dd>1//5 && continue
                    for (t,cut) in enumerate(cuts158)
                        100g>=cut*v[1,z,j] && (risk[t,z,j]=min(risk[t,z,j],dd))
                    end
                end
            end
        end
    end
    (;v,U,risk)
end
function output158()
    io=IOBuffer()
    head=["id","state","C","E","M","fee","step","K","U","P","B","Pban","Bban"]
    extra=[z*name for z in ("P","B") for name in (rules158...,"ideal","entry","exit","entry1","exit1","dd100","dd99","dd95")]
    println(io,join(vcat(head,extra),","))
    for (i,r) in enumerate(artificial()),spec in specs158
        (;v,U,risk)=pair158(r,spec)
        for (j,(C,E,M)) in enumerate(states158)
            row=Any[i,j,C,E,M,spec...,U,v[1,:,j]...,v[7,:,j]...]
            if spec==first(specs158)
                for z in 1:2
                    append!(row,v[2:end,z,j])
                    for (mode,cap) in ((0,2),(1,2),(2,2),(1,1),(2,1))
                        push!(row,endpoint158(r,C,E,M,mode,cap)[z])
                    end
                    append!(row,risk[:,z,j])
                end
            else
                append!(row,fill("",length(extra)))
            end
            println(io,join(row,","))
        end
    end
    String(take!(io))
end
if abspath(PROGRAM_FILE)==@__FILE__
    write(joinpath(@__DIR__,"../results/E158.csv"),output158())
end
