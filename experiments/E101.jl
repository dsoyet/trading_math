include("E100.jl")
function long101(B)
    A=zeros(BigInt,2B+2,2B+2)
    N=size(A,1)
    for d=0:2B
        for (move,w) in ((2*(3-B),14),(2*(B-1),1))
            j=d+max(1,move)>2B ? N : max(1,d+move)+1
            A[d+1,j]+=w*Q100÷15
        end
    end
    A[N,N]=Q100
    A
end
function check101(B,ls)
    S=transition100(B)
    T=long101(B)
    row=zeros(BigInt,1,size(S,1))
    row[1]=Q100
    for l in ls
        row=(row*(l==2 ? S : T)) .>> 128
    end
    dead=0
    q=length(ls)
    for mask=0:(1<<q)-1
        e=peak=dd=0
        for (i,l) in enumerate(ls)
            e-=1
            dd=max(dd,peak-e)
            e+=isodd(mask>>(i-1)) ? -2l : 2l
            peak=max(peak,e)
            e-=1
            dd=max(dd,peak-e)
        end
        dd>2B && (dead+=14^(q-count_ones(mask)))
    end
    @assert row[end]*15^q<=Q100*dead<=(Q100-sum(row[1:end-1]))*15^q
end
function run101()
    for B=5:12,i=1:9,j=i+1:10
        ls=fill(2,10)
        ls[i]=ls[j]=B-2
        check101(B,ls)
    end
    rows=NamedTuple[]
    for B in (9,12,15,18,24,32,48)
        A=transition100(B)
        for _=1:B-6
            A=square100(A)
        end
        T=long101(B)
        for (kind,word) in ((:base,"AAAA"),(:pair,"AATTAA"),(:apart,"ATAATA"))
            row=zeros(BigInt,1,size(A,1))
            row[1]=Q100
            for x in word
                row=(row*(x=='A' ? A : T)) .>> 128
            end
            lo=row[end]
            hi=Q100-sum(row[1:end-1])
            @assert 0<=lo<=hi<=Q100 && hi-lo<Q100÷10^18
            @assert 20hi<=Q100 || 20lo>Q100
            k=count(==('T'),word)
            q=(1<<(B-4))+k
            n=4q-2+k*(B-4)
            push!(rows,(;B,kind,q,n,lo,hi,unit=Q100,feasible=Int(20hi<=Q100),status="BOUNDED"))
            println((B,kind,Float64(lo/Q100)))
        end
    end
    write3("E101.csv",rows)
end
abspath(PROGRAM_FILE)==(@__FILE__) && now()<limit3 && run101()
