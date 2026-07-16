    subroutine SpecialTreat
    use MODULE_CFD
    implicit none
    real*8 UVW0(1:3),f,x
    integer m,kj,iflag(3)   !定义变量

    !马赫数渐增
    if(SSJBS > DCDDCS .or. MHSJZ == 0) then
        LLMHS = LLMHS0
    else
        LLMHS = max(min((LLMHS0 - MHSCC) / GDBS * (XSJBS-CSBS) + MHSCC,LLMHS0),MHSCC)
    endif
    UVW_inf = (/LLMHS*cos(LLCHJ)*cos(LLYJ),-LLMHS*sin(LLCHJ),LLMHS*cos(LLCHJ)*sin(LLYJ)/)
    
    !精度渐增
    if(JDJZ /= 0 .and. SSJBS == SSJBS0 + 1 .and. SSJBS <= DCDDCS) then
        if(XSJBS <= JDCSBS) then 
            YFPZCGJD = 0.d0
            YFPZCG = 1
        else
            YFPZCG = YFPZCG0
            YFPZCGJD = max(min(1.d0 / JDGDBS * (XSJBS-JDCSBS),1.d0),0.d0)
        endif
    endif
    end