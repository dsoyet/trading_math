using Random
include("../src/data.jl")
function templates(n)
    result=Tuple{Vector{Int},Int}[]
    for v in Iterators.product(ntuple(_->-1:3,n)...)
        count(==(2),v)>0 || (3 in v && continue)
        3 in v && findfirst(==(3),v)<findfirst(==(2),v) && continue
        all(j->!(j in v) || findlast(==(j),v)-findfirst(==(j),v)+1==count(==(j),v),2:3) || continue
        push!(result,(collect(v),max(0,maximum(v)-1)))
    end
    result
end
function candidates(r,ts)
    n=length(r)-2
    rows=Set{Vector{Rational{Int}}}()
    for (v,b) in ts
        if b==0
            push!(rows,v)
            continue
        end
        h=[sum(r[t+j-1]*min(v[t],1)*(v[t]<2) for t=1:n) for j=1:3]
        x=[sum(r[t+j-1]*(v[t]==2) for t=1:n) for j=1:3]
        if b==1
            for (i,j) in ((1,2),(1,3),(2,3))
                x[i]==x[j] && continue
                z=(h[j]-h[i])//(x[i]-x[j])
                abs(z)<=1 && push!(rows,[l==2 ? z : l//1 for l in v])
            end
        else
            y=[sum(r[t+j-1]*(v[t]==3) for t=1:n) for j=1:3]
            a,d=x[2]-x[1],x[3]-x[1]
            f,g=y[2]-y[1],y[3]-y[1]
            j,k=h[1]-h[2],h[1]-h[3]
            det=a*g-f*d
            det==0 && continue
            z=(j*g-k*f)//det
            w=(a*k-j*d)//det
            max(abs(z),abs(w))<=1 && push!(rows,[l==2 ? z : l==3 ? w : l//1 for l in v])
        end
    end
    [(q=q,tv=sum(abs,diff([0;q;0])),v=minimum(sum(r[t+j-1]*q[t] for t=1:n) for j=1:3),
      trades=count(t->q[t]!=0 && (t==1 || q[t]*q[t-1]<=0),1:n)) for q in rows]
end
function search()
    rng=Xoshiro(909090)
    found=Set{String}()
    logs=String[]
    for n=3:6
        ts=templates(n)
        for it=1:2500
            r=rand(rng,[-5,-4,-3,-2,-1,1,2,3,4,5],n+2)
            rows=candidates(r,ts)
            prev=nothing
            for c in (1//100,1//8,1//3,2//3,9//10,5//4,7//4)
                prof=[z.v-c*z.tv for z in rows]
                best,i=findmax(prof)
                best<=0 && break
                count(==(best),prof)==1 || continue
                z=rows[i]
                if !isnothing(prev) && z.trades>prev[1].trades && !("count" in found)
                    push!(logs,"count $n $it $r $prev $z $c")
                    push!(found,"count")
                end
                if c==1//100 && z.tv>sum(abs,diff([0;sign.(r[2:end-1]);0])) && !("tv" in found)
                    push!(logs,"tv $n $it $r $z $c")
                    push!(found,"tv")
                end
                prev=(z,c)
            end
            length(found)==2 && break
        end
        length(found)==2 && break
    end
    atomic(io->foreach(s->println(io,s),logs),joinpath(out,"phase2","E009.txt"))
    foreach(println,logs)
end
search()
