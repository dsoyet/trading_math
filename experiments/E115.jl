include("phase3.jl")
include("read3.jl")
function d074(K,joint)
    h=2K
    m=2h
    d=joint ? h : K
    C=8h+8
    s=m+h
    n=2m+h+d-1
    B=joint ? 2h+1 : 4d+1
    function price(t)
        if joint
            t<=h && return -2t
            t<m && return C+h
            t<s+m && return C-min(t-m,2h)
            return C+1-(t-s-m)
        end
        t<=h && return 0
        t<m && return C+3d
        t<s && return iseven(t-m) ? C+(t-m)÷2 : C+3d+t-m+1
        t<s+m && return C+d-min(t-s,d)
        C+2d+1-2max(0,t-s-m-h)
    end
    (;p=200 .+ price.(0:n+h),m,h,d,n,B,C)
end
function case115(K,joint)
    (;p,m,h,d,n,B,C)=d074(K,joint)
    offsets=[(i,j) for i=0:h for j=0:h if !joint || i==j]
    function play(a,side,i,j,e,peak)
        e-=1
        peak-e>2B && return nothing
        for t=a+i+1:a+m+j
            e+=2side*(p[t+1]-p[t])
            peak=max(peak,e)
            peak-e>2B && return nothing
        end
        e-=1
        peak-e>2B ? nothing : (e,peak)
    end
    best=zeros(Int,h+1)
    choices=0
    for a=0:n-m,side in (-1,1)
        states=[play(a,side,i,j,0,0) for (i,j) in offsets]
        any(isnothing,states) && continue
        pay=[first.(states)]
        for b=a+m+h:n-m,sign in (-1,1)
            scores=Int[]
            for (e,peak) in states
                worst=typemax(Int)
                for (i,j) in offsets
                    r=play(b,sign,i,j,e,peak)
                    if isnothing(r)
                        worst=typemin(Int)
                        break
                    end
                    worst=min(worst,first(r))
                end
                push!(scores,worst)
            end
            all(scores.<=pay[1]) || push!(pay,scores)
        end
        scratch=similar(first(pay))
        for mask=1:(1<<length(pay))-1
            k=count_ones(mask)
            k>h+1 && continue
            fill!(scratch,typemin(Int))
            for i in eachindex(pay)
                isodd(mask>>(i-1)) && (scratch.=max.(scratch,pay[i]))
            end
            best[k]=max(best[k],minimum(scratch))
            choices+=1
        end
    end
    best=accumulate(max,best)
    @assert best==[2(C-1+d-d÷k) for k=1:h+1] (K,joint,best)
    println((K,joint,best,choices))
    [(;K,joint,n,m,B,C,k,unit=2,lower=best[k],upper=best[k],choices,status="EXACT") for k=1:h+1]
end
function run115()
    write3("E115.csv",reduce(vcat,(case115(K,j) for K=1:5 for j in (false,true))))
end
abspath(PROGRAM_FILE)==(@__FILE__) && now()<limit3 && run115()
