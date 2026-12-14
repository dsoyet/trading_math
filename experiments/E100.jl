include("phase3.jl")
include("read3.jl")
const Q100=big(1)<<128
function transition100(B)
    A=zeros(BigInt,2B+2,2B+2)
    N=size(A,1)
    for d=0:2B
        for (next,w) in ((max(d-2,1),14),(d+6,1))
            j=max(d+1,next)>2B ? N : next+1
            A[d+1,j]+=w*Q100÷15
        end
    end
    A[N,N]=Q100
    A
end
function square100(A)
    N=size(A,1)
    R=zeros(BigInt,N,N)
    for i=1:N,k=1:N
        iszero(A[i,k]) && continue
        for j=1:N
            iszero(A[k,j]) || (R[i,j]+=A[i,k]*A[k,j])
        end
    end
    R .>> 128
end
function brute100(B)
    A=transition100(B)
    row=A[1:1,:]
    for q=1:12
        dead=0
        for mask=0:(1<<q)-1
            e=peak=dd=0
            for i=0:q-1
                e-=1
                dd=max(dd,peak-e)
                e+=isodd(mask>>i) ? -4 : 4
                peak=max(peak,e)
                e-=1
                dd=max(dd,peak-e)
            end
            dd>2B && (dead+=14^(q-count_ones(mask)))
        end
        @assert row[end]*15^q<=Q100*dead<=(Q100-sum(row[1:end-1]))*15^q
        row=(row*A) .>> 128
    end
end
function run100()
    foreach(brute100,1:10)
    rows=NamedTuple[]
    for B in (6,9,12,15,18,24,32,48)
        A=transition100(B)
        for r=0:B+1
            j=r-B
            if j in (-3,-2,0,1)
                q=1<<r
                lo=A[1,end]
                hi=Q100-sum(A[1,1:end-1])
                @assert 0<=lo<=hi<=Q100 && hi-lo<Q100÷10^18
                @assert 20hi<=Q100 || 20lo>Q100
                push!(rows,(;B,j,q,n=4q-2,lo,hi,unit=Q100,feasible=Int(20hi<=Q100),status="BOUNDED"))
                println((B,j,Float64(lo/Q100),1-exp(-121*2.0^j/510)))
            end
            r<B+1 && (A=square100(A))
        end
    end
    write3("E100.csv",rows)
end
abspath(PROGRAM_FILE)==(@__FILE__) && now()<limit3 && run100()
