isdefined(@__MODULE__,:read174) || include("figures174.jl")
function figures180()
    d=read174("E181")
    f=read174("E186")
    main=Dict((x.kind,x.K,x.mode)=>x for x in d if x.account=="P" && x.e==x.peak==200)
    fb=Dict((x.K,x.mode)=>x for x in f if x.account=="P" && x.e==x.peak==200)
    io=IOBuffer()
    put(t)=println(io,t)
    rect(x,y,w,h,c)=put("""<rect x="$x" y="$y" width="$w" height="$h" fill="$c" rx="3"/>""")
    label(x,y,t,n=18,c="#1a3448",a="start")=put("""<text x="$x" y="$y" fill="$c" font-size="$n" text-anchor="$a">$t</text>""")
    line(t,c,w=3)=put("""<polyline points="$t" stroke="$c" fill="none" stroke-width="$w"/>""")
    teal,orange,blue,grey="#06776f","#ba501b","#475ab4","#5a7181"
    put("""<svg xmlns="http://www.w3.org/2000/svg" width="1440" height="1200" viewBox="0 0 1440 1200">""")
    rect(0,0,1440,1200,"#f2f6f8")
    put("""<g font-family="Arial, Microsoft YaHei, sans-serif">""")
    label(44,55,"减仓之后，何时必须回补？",34)
    label(44,93,"1280 期双路径  /  20% 峰值保护  /  每格 1 期误差  /  手续费已扣除",20)
    for (i,h) in enumerate(("joint","ind"))
        x=40+690(i-1)
        rect(x,119,665,440,"white")
        label(x+25,163,i==1 ? "共同平移 · 固定计划重选" : "独立错位 · 固定计划重选",23)
        for (j,(s,c)) in enumerate(zip(("自由","禁快速回补","禁任何恢复"),(teal,orange,blue)))
            label(x+32+168(j-1),202,s,17,c)
        end
        for y in 0:200:600
            v=493-round(Int,y*0.4)
            line("$(x+72),$v $(x+616),$v","#dce3ed",1)
            label(x+60,v+6,y,16,grey,"end")
        end
        for k in 0:8:64
            label(x+72+8.5k,525,k,16,grey,"middle")
        end
        for (m,c) in zip(("C","no128","U"),(blue,orange,teal))
            pts=["$(x+72+8.5k),$(493-round(Int,0.4main[(h,k,m)].fixed))" for k in 0:64]
            line(join(pts," "),c)
        end
    end
    rect(40,581,1355,257,"white")
    label(66,623,"独立错位 · 95% 近优集合中的快速回补必要性",23)
    label(1000,623,"深色为必须，浅色为可以避免",17,grey)
    for (j,s) in enumerate(("固定计划","反馈 · 至少一种历史","反馈 · 每种历史"))
        label(69,677+44(j-1),s,17)
        for k in 0:64
            x=j==1 ? main[("ind",k,"no128")] : fb[(k,j==2 ? "no128" : "oneAvoid")]
            rect(309+16k,654+44(j-1),15,29,x.must>=4 ? teal : "#e2ebee")
            j==3 && k%8==0 && label(316+16k,807,k,15,grey,"middle")
        end
    end
    rect(40,858,1355,304,"white")
    label(66,901,"不同阶段 · 禁止快速回补的机会成本",23)
    label(730,901,"独立全整数错位，固定重选，深色为损失较大",17,grey)
    for (j,(z,e,p,s)) in enumerate((("P",200,200,"峰值初期"),("P",400,400,"峰值过渡"),
        ("P",10000,10000,"峰值释放"),("P",200,240,"峰值再入"),("R",200,200,"本金初期")))
        y=954+40*(j-1)
        label(69,y+19,s)
        rows=filter(x->x.account==z && x.e==e && x.peak==p && x.mode=="no128" && x.kind=="ind",d)
        for k in 0:8:64
            x=302+14k
            val=only(r.cost for r in rows if r.K==k)
            j==1 && label(x+52,y-11,"K=$k",16,grey,"middle")
            col=val==0 ? "#e2ebee" : val<60 ? "#ffd7ae" : val<120 ? "#e8995a" : orange
            rect(x,y-3,105,32,col)
            label(x+52,y+19,val,17,val>=120 ? "white" : "#1a3448","middle")
        end
    end
    label(43,1190,"K = 64 对应总期限的 5%、局部 128 期的 50%。快速指计划在下一格回补，实际成交间距另检验。",17,grey)
    put("</g></svg>")
    String(take!(io))
end
if abspath(PROGRAM_FILE)==@__FILE__
    write(joinpath(@__DIR__,"../results/retiming180.svg"),figures180())
end
