include("phase3.jl")
include("read3.jl")
include("../src/solve.jl")
function minor48(x,I,J)
    I==0 && return Int128(1)
    t=trailing_zeros(I)+1
    B=I&(I-1)
    v=Int128(0)
    d=1
    original=J
    while J!=0
        j=trailing_zeros(J)+1
        J=J&(J-1)
        v+=d*x[t+j-1]*minor48(x,B,original⊻(1<<(j-1)))
        d=-d
    end
    v
end
# If a non-negative kernel vector exists, a support-minimal one has
# nullity 1, so it is given by signed cofactors of k-1 selected rows.
function kernel48(x,b,m)
    if b>=m
        v=(1<<m)-1
        minor48(x,v,v)!=0 && return (:positive,0)
    end
    full=1<<m
    degenerate=false
    if b<m
        for J=1:full-1
            if count_ones(J)==b && minor48(x,(1<<b)-1,J)==0
                degenerate=true
                break
            end
        end
    else
        degenerate=true
    end
    for J=1:full-1
        k=count_ones(J)
        k<=b+1 && (degenerate || k==b+1) || continue
        s=[j for j=1:m if !iszero((J>>(j-1))&1)]
        for I=0:(1<<b)-1
            count_ones(I)==k-1 || continue
            c=[(-1)^i*minor48(x,I,J⊻(1<<(j-1))) for (i,j) in enumerate(s)]
            (all(>(0),c) || all(<(0),c)) || continue
            all(t->sum(c[i]*x[t+j-1] for (i,j) in enumerate(s))==0,1:b) || continue
            return (k==b+1 ? :interior : :singular_zero,J)
        end
    end
    (:positive,0)
end
function main48()
    mkpath(phase3)
    path=joinpath(phase3,"E048.csv")
    check=joinpath(phase3,"E048-check.csv")
    for b=1:5,m in (3,5)
        now()<limit3 || return
        seen3(path,"$b,$m") && continue
        a=sing=0
        masks=UInt8[]
        tic=time()
        for i=1:8192
            x=rand(Xoshiro(2610000+i),-10000:10000,9)[1:b+m-1]
            label,mask=kernel48(x,b,m)
            a+=label==:interior
            sing+=label==:singular_zero
            push!(masks,UInt8(mask))
            if i<=128 && !seen3(check,"$b,$m,$i")
                o=robust(x./10000,(m-1)÷2)
                @assert mask>0 ? abs(o.upper)<1e-7 : o.lower>0
                checkpoint3(check,(;b,m,i,mask,status=o.status,lo=o.lower,hi=o.upper,gap=o.err,sec=o.seconds,
                    minabs=minimum(abs,o.q),q=join(o.q,':'),w=join(o.λ,':')))
            end
        end
        file="E048-$b-$m.txt"
        atomic(io->println(io,bytes2hex(masks)),joinpath(phase3,file))
        checkpoint3(path,(;b,m,N=8192,interior=a,singular=sing,positive=8192-a-sing,sec=time()-tic,file))
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && main48()
