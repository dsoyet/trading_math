include("phase3.jl")
include("read3.jl")
include("../src/ticketclock.jl")
function trend57(n,c,E,k,mode)
    g=maximum(last,E)-minimum(first,E)
    w=maximum(u-v for (u,v) in E)
    h=2c+w
    A=h+g
    L=max(1+w,ceil(Int,h))
    kap=mode==:miss ? 1 : 2
    charge=kap==1 ? -h : maximum(v-u for (u,v) in E)-w
    val=full=alllen=0.
    nlo=nhi=0
    for m=kap*k+1:(n+g)÷(L+g)
        T=n+g-m*g
        for t=m*L:T
            q,r=divrem(t,m)
            z=t-m*h-k*charge-kap*(k*q+min(r,k))
            alllen=max(alllen,z)
            t==T && (full=max(full,z))
            t in (T,T÷m*m) || continue
            if z>val
                val=z
                nlo=nhi=m
            elseif z==val
                nhi=m
            end
        end
    end
    @assert val==alllen
    (;val,full,nlo,nhi,scale=A==0 ? missing : sqrt(kap*k*(n+g)/A))
end
function run57()
    rows=NamedTuple[]
    for n in (8,17,32,65,128,257),c in (0.,.5),kind in timings
        E=timing(1,kind)
        B=ticketbook(ones(n+2),1,E,c)
        for k in (1,2),mode in (:miss,:flip)
            now()<limit3 || return
            st=@elapsed z=ticketsolve(B,k,mode)
            y=trend57(n,c,E,k,mode)
            m=length(z.ts)
            @assert y.val==z.v==z.upper && y.nlo<=m<=y.nhi
            push!(rows,(;n,c,kind,k,mode,m,z.v,z.upper,z.theta,y.full,y.nlo,y.nhi,y.scale,sec=st,plan=ticketword(z.ts)))
        end
    end
    write3("E057.csv",rows)
end
run57()
