include("../src/data.jl")
function search()
    rng=Xoshiro(250025)
    for n=4:20
        for j=1:200000
            x=rand(rng,(-5,-4,-3,-2,-1,1,2,3,4,5),n-1)
            abs(sum(x)) in 1:5 || continue
            push!(x,-sum(x))
            a=circshift(x,1)
            b=circshift(x,-1)
            for (u,v) in ((1,0),(1,1),(2,1),(1,2),(3,1),(2,3))
                y=u*(a+b)+v*x
                any(iszero,y) && continue
                q=sign.(y)
                dot(q,a)==dot(q,b) || continue
                dot(q,x)>=dot(q,a) && (v==0 || dot(q,x)==dot(q,a)) || continue
                k=findfirst(i->q[i]!=q[mod1(i-1,n)],1:n)
                isnothing(k) && continue
                seq=circshift(x,1-k)
                z=circshift(q,1-k)
                start=findall(i->z[i]!=z[mod1(i-1,n)],1:n)
                t=diff([start;n+1])
                g=[sum(z[l]*seq[l] for l=i:i+d-1) for (i,d) in zip(start,t)]
                any(iszero,g) && continue
                any(>(0),g) && any(<(0),g) || continue
                sum(t[g.>0])*count(<(0),g)<sum(t[g.<0])*count(>(0),g) || continue
                return (;n,j,u,v,seq,z,t,g,profits=(dot(q,a),dot(q,x),dot(q,b)),margin=minimum(abs,y))
            end
        end
    end
end
a=search()
println(a)
atomic(io->println(io,a),joinpath(out,"phase2","E025.txt"))
