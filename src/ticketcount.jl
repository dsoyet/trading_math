# Integer scores. Padded time interval [a,b+gap) is reserved, ending at n+gap at latest.
function ticketcounts(B,g)
    m=B.n+B.gap
    cut=m÷2
    @assert all(isinteger,g)
    edges=[(t.a,t.b+B.gap,Int(g[j])) for (j,t) in enumerate(B.tickets)]
    function prefixcounts(edges,n)
        p=Vector{Vector{Int}}(undef,n+1)
        p[1]=[0]
        for t=1:n
            vals=copy(p[t])
            for (a,b,r) in edges
                b==t || continue
                append!(vals,(z+r for z in p[a+1]))
            end
            sort!(vals)
            p[t+1]=vals
        end
        p
    end
    left=prefixcounts(edges,cut)
    right=prefixcounts([(m-b,m-a,r) for (a,b,r) in edges],m-cut)
    # The zero pseudo-edge counts exactly the schedules with no crossing order.
    cross=[(cut,cut,0);filter(e->e[1]<cut<e[2],edges)]
    V=maximum(left[a+1][end]+right[m-b+1][end]+r for (a,b,r) in cross)
    function hits(floor)
        count=0
        for (a,b,r) in cross
            l,u=left[a+1],right[m-b+1]
            length(l)>length(u) && ((l,u)=(u,l))
            for x in l
                count=Base.Checked.checked_add(count,length(u)+1-searchsortedfirst(u,floor-r-x))
            end
        end
        count
    end
    total=sum(big(length(left[a+1]))*length(right[m-b+1]) for (a,b,_) in cross)
    (;V,total=Int(total),hits)
end
