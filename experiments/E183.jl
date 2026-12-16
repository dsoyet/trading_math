isdefined(@__MODULE__,:ac180) || include("clock180.jl")
function batch183()
    io=IOBuffer()
    println(io,"arrival,K,value,minQ,maxQ,minAtPrice,maxAtPrice")
    for t in 1:4,k in (0,32,64)
        y=ntuple(i->i<=t+1 ? -div(12*(i-1),t) : -12+div(36*(i-1-t),5-t),6)
        v=-bad174
        qs=Int[]
        holds=Int[]
        for q in plans174
            issorted(q) && !iszero(sum(q)) || continue
            g=bad174
            for d in -k:k
                marks=ntuple(i->price180(old180[i]+d,old180,y),6)
                if !mask174(q,marks)[4]
                    g=-bad174
                    break
                end
                g=min(g,sum(q[i]*(marks[i+1]-marks[i]) for i in 1:5)-2q[5])
            end
            if g>v
                empty!(qs)
                empty!(holds)
                v=g
            end
            if g==v
                push!(qs,q[t+1])
                push!(holds,k==0 ? q[t+1] : q[t],q[t+1])
            end
        end
        println(io,join((256t,k,v,extrema(qs)...,extrema(holds)...),","))
    end
    String(take!(io))
end
# Known prefix. Only the next order moves, exit and previous actions are unchanged.
function batch184()
    io=IOBuffer()
    println(io,"sample,K,action,next,value")
    for name in (:bounce,:fail,:wave),k in (0,16,32,48,64)
        p=old180
        y=name==:wave ? wave174 : name==:bounce ? (0,18,4,24,8,34) : (0,18,4,-8,-20,-32)
        for a in (name==:wave ? (0,2,4,6) : (0,))
            best=-bad174
            pick=0
            for z in (name==:wave ? (0:2:6) : (0:2:2))
                q=name==:wave ? (0,2,6,a,z) : (2,0,z,z,z)
                value=bad174
                for d in -k:k
                    v=ntuple(i->price180(p[i]+(i==(name==:wave ? 5 : 3) ? d : 0),p,y),6)
                    if !mask174(q,v)[6]
                        value=-bad174
                        break
                    end
                    g=sum(q[i]*(v[i+1]-v[i]) for i in 1:5)-q[1]-q[5]-sum(abs(q[i]-q[i-1]) for i in 2:5)
                    value=min(value,g)
                end
                name==:wave && value<=best && continue
                pick=z
                best=value
                name==:wave || println(io,join((name,k,a,z,value),","))
            end
            name==:wave && println(io,join((name,k,a,pick,best),","))
        end
    end
    String(take!(io))
end
if abspath(PROGRAM_FILE)==@__FILE__
    write(joinpath(@__DIR__,"../results/E183.csv"),batch183())
    write(joinpath(@__DIR__,"../results/E184.csv"),batch184())
end
