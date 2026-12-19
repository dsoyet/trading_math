isdefined(@__MODULE__,:Ticket201) || include("E201.jl")
function exact205()
    io=IOBuffer()
    println(io,"p4,side,mode,K,den,entered,win,hit,tenths,solid,secure")
    for p in 1:3
        tab=zeros(Int,2,3,3,7)
        for n in 0:4095
            s=[-1;-1;[isodd(n>>i) ? 1 : -1 for i in 0:11]]
            same=count(==(0),diff(s[2:end]))
            mass=p^same*(4-p)^(12-same)
            j=findfirst(t->s[t+1]==s[t+2]==1,2:6)
            for side in 1:2,k in 0:2,mode in 1:3
                ds=mode==1 ? (-k:k) : mode==2 ? (0:k) : (k:k)
                tab[side,mode,k+1,1]+=mass*length(ds)
                side==2 && isnothing(j) && continue
                e=side==1 ? 0 : j+1
                worst=100
                for d in ds
                    z=10sum(@view s[e+d+3:e+d+6])-2
                    worst=min(worst,z)
                    tab[side,mode,k+1,2]+=mass
                    tab[side,mode,k+1,3]+=mass*(z>0)
                    tab[side,mode,k+1,4]+=mass*(z>=20)
                    tab[side,mode,k+1,5]+=mass*z
                end
                tab[side,mode,k+1,6]+=mass*length(ds)*(worst>0)
                tab[side,mode,k+1,7]+=mass*length(ds)*(worst>=20)
            end
        end
        for side in 1:2,mode in 1:3,k in 0:2
            row201(io,p,(:L,:R)[side],(:joint,:late,:point)[mode],k,tab[side,mode,k+1,:]...)
        end
    end
    String(take!(io))
end
function curves206(data)
    tbl=Dict{Tuple{String,Int,String,String,String,Int},Vector{Float64}}()
    for line in split(chomp(data),'\n')[2:end]
        r=split(line,',')
        tbl[(r[1],parse(Int,r[2]),r[3],r[4],r[5],parse(Int,r[6]))]=
            [x=="NA" ? NaN : parse(Float64,x) for x in r[7:end]]
    end
    tbl
end
function changes206(data)
    tbl=curves206(data)
    io=IOBuffer()
    println(io,"group,raw,left,rightClock,mode,metric,from,to,sign,firstGap,lastGap")
    groups=sort(unique(x[1] for x in keys(tbl)))
    for g in groups, raw in 0:1, left in ("L","matchedL"), clock in ("equal","deadline"), mode in modes201
        raw==1 && left=="matchedL" && continue
        for (i,m) in ((4,:winIn),(5,:hitIn),(6,:meanIn),(7,:winAll),(8,:hitAll),(9,:meanAll),(13,:avgWorstIn),(18,:solidIn),(19,:solidAll))
            left=="matchedL" && m in (:winAll,:hitAll,:meanAll,:solidAll) && continue
            gap=[tbl[(g,raw,"R",clock,string(mode),k)][i]-tbl[(g,raw,left,"equal",string(mode),k)][i] for k in 0:maxk201(mode)]
            a=1
            for j in eachindex(gap)
                if j==length(gap) || sign(gap[j+1])!=sign(gap[j])
                    row201(io,g,raw,left,clock,mode,m,a-1,j-1,Int(sign(gap[a])),gap[a],gap[j])
                    a=j+1
                end
            end
        end
    end
    String(take!(io))
end
function leave207(data)
    d=Dict{Tuple{String,Int,Int},Vector{Float64}}()
    for line in split(chomp(data),'\n')[2:end]
        r=split(line,',')
        k=(String(r[1]),parse(Int,r[2]),parse(Int,r[4]))
        v=get!(d,k,zeros(8))
        n=parse(Int,r[6])
        j=r[3]=="L" ? 0 : 4
        v[j+1]=n
        if n>0
            v[j+2:j+4]=n*parse.(Float64,r[8:10])
        end
    end
    io=IOBuffer()
    println(io,"group,K,metric,odd,even,minLeave,maxLeave,paired,positive,seriesMean")
    for g in sort(unique(x[1] for x in keys(d))),k in (0,1,5,16)
        ids=sort([x[2] for x in keys(d) if x[1]==g && x[3]==k])
        v=[d[(g,i,k)] for i in ids]
        total=sum(v)
        for (j,name) in enumerate((:win,:hit,:mean))
            gap(x)=x[j+5]/x[5]-x[j+1]/x[1]
            cuts=[gap(total-y) for y in v]
            indiv=filter(isfinite,gap.(v))
            row201(io,g,k,name,gap(sum(v[isodd.(ids)])),gap(sum(v[iseven.(ids)])),
                   minimum(cuts),maximum(cuts),length(indiv),count(>(0),indiv),mean(indiv))
        end
    end
    String(take!(io))
end
if abspath(PROGRAM_FILE)==@__FILE__
    write(joinpath(out,"E205.csv"),exact205())
    write(joinpath(out,"E206.csv"),changes206(read(joinpath(out,"E201.csv"),String)))
    write(joinpath(out,"E207.csv"),leave207(read(joinpath(out,"E204.csv"),String)))
end
