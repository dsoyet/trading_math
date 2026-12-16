# If equity becomes negative, a smaller peak can increase the loss fraction.
# Keep the Pareto-minimal (equity, peak) pairs for each independent suffix.
function underwater163(r,book,id,kind,k,account,bands)
    _,e,M=account
    w=(1,1)
    for side in (kind==:mix ? (1,2) : (0,))
        states=[(e,M)]
        for j in book.plans[id]
            j==1 && break
            t,u,x,z=book.arcs[j]
            days=kind in (:ind,:mix,kind163(book.arcs[j])) ?
                ((side==2 ? 0 : -k):(side==1 ? 0 : k)) : (0:0)
            next=Tuple{Int,Int}[]
            for (base,peak) in states,d in days
                block=bands[65+d,j]
                if base+block.a<0
                    y=base
                    m=peak
                    at=256+128t+d
                    for i in 257+128t-64:at
                        y+=x*r[i]
                        m,w=tick163(y,m,w)
                    end
                    y-=abs(z-x)
                    m,w=tick163(y,m,w)
                    for i in at+1:256+128u-64
                        y+=z*r[i]
                        m,w=tick163(y,m,w)
                    end
                end
                # For a single fixed offset, f=5g-4*local_peak.
                push!(next,(base+block.g,max(peak,base+div(5*block.g-block.f,4))))
            end
            empty!(states)
            for s in sort!(next)
                (isempty(states) || last(states)[2]>s[2]) && push!(states,s)
            end
        end
    end
    w
end
