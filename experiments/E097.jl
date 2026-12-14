include("phase3.jl")
include("read3.jl")
function block97(mode,m,d,z)
    codes=[x for x in Iterators.product(ntuple(_->(-1,1),d)...) if prod(x)==z]
    for j=1:d
        @assert length(Set(Tuple(x[i] for i=1:d if i!=j) for x in codes))==2^(d-1)
    end
    prob=Rational{Int}[]
    for shift=0:d-1
        n=cld(m+shift,d)
        hits=total=0
        for blocks in Iterators.product(fill(codes,n)...)
            allplus=allminus=true
            for i=shift:shift+m-1
                v=blocks[i÷d+1][i%d+1]
                allplus &= v==1
                allminus &= v== -1
            end
            hits+=allplus || (mode==:sign && allminus)
            total+=1
        end
        full=count(j->j*d>=shift && (j+1)*d<=shift+m,0:n-1)
        expected=(1+z)^full//2^(m-(mode==:sign))
        @assert hits//total==expected
        push!(prob,hits//total)
    end
    value=mode==:sign ? mean(prob) : (1+mean(prob))/2^(m-1)
    if mode==:size
        @assert value==(1+(1+z//m)/2^m)/2^(m-1)
    end
    (;mode,m,d,z,phases=join(prob,':'),value,status="EXACT")
end
function run97()
    rows=NamedTuple[]
    for m=3:2:9,z in (-1,1)
        push!(rows,block97(:size,m,m,z))
        for d in unique([4,max(m-1,4)])
            push!(rows,block97(:sign,m,d,z))
        end
    end
    write3("E097.csv",rows)
end
abspath(PROGRAM_FILE)==(@__FILE__) && now()<limit3 && run97()
