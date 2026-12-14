include("E092.jl")
function periods93(k,J)
    B=2+6k+2J
    period=fill(4,k)
    count=valid=0
    biggest=0
    accepted=String[]
    function visit(i,left)
        if i<k
            for u=0:left
                period[i]=4+u
                visit(i+1,left-u)
            end
            return
        end
        period[k]=4+left
        count+=1
        @assert sum(period)==J
        ls=repeat(period,3)
        stats=compressed92(ls,2,k,2,1)
        diff=2maximum(period)+6-4minimum(period)
        @assert (stats.amount<=B)==(diff<=0)
        if diff<=0
            valid+=1
            push!(accepted,join(period,':'))
        else
            firstmax=argmax(period)
            start=firstmax==1 ? k+1 : firstmax
            stop=start+k
            skip=argmin(view(ls,start:stop))+start-1
            @assert 1<start<skip<stop<length(ls)
            drop=2
            for j=start:stop
                sign=j==skip ? 1 : -1
                drop+=2
                for _=1:ls[j]-2sign
                    drop-=2sign
                end
            end
            @assert B+diff==drop<=stats.amount
            biggest=max(biggest,diff)
        end
    end
    visit(1,J-4k)
    @assert count==binomial(J-3k-1,k-1)
    (;k,J,B,count,valid,biggest,status="EXACT",accepted=join(accepted,'|'))
end
function run93()
    write3("E093.csv",[periods93(k,4k+r) for k=2:6 for r=0:9])
end
abspath(PROGRAM_FILE)==(@__FILE__) && now()<limit3 && run93()
