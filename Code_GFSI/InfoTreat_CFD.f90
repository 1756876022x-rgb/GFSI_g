
    !写给CFD计算的参数
    subroutine InfoTreat_GFSI2CFD()
    use MODULE_GFSI
    use MODULE_CFD, only: &
    DTREAL_ => DTREAL, &
    TOTAL_TIME_ => TOTAL_TIME, &
    DCDDCS_ => DCDDCS, &
    FDCDDZS_=> FDCDDZS, &
    XSJDDZS_NS_ => XSJDDZS_NS, &
    SFYCL_ => SFYCL, &
    NXJSLX_ => NXJSLX, &
    LLMHS_ => LLMHS, &
    LLYJ_ => LLYJ, &
    LLCHJ_ => LLCHJ, &
    LNS_ => LNS, &
    LLWD_ => LLWD, &
    BMWD_ => BMWD, &
    YFGSLX_ => YFGSLX, &
    YFPZCG_ => YFPZCG, &
    XZQLX_ => XZQLX, &
    XZQCS_VENK_ => XZQCS_VENK, &
    MXDSJSFF_ => MXDSJSFF, &
    DDZS_NS_ => DDZS_NS, &
    SJTJFF_ => SJTJFF, &
    CFL_NS_ => CFL_NS, &
    SLBZ_NS_ => SLBZ_NS, &
    ZLMX_TL_ => ZLMX_TL, &
    TLCLB_TL_ => TLCLB_TL, &
    TU0_TL_ => TU0_TL, &
    CFL_TL_ => CFL_TL, &
    JGBS_CZ_ => JGBS_CZ , &
    JGBS_QDL_ => JGBS_QDL, &
    JGBS_LC_ => JGBS_LC, &
    JGBS_LCBC_ => JGBS_LCBC, &
    CKCD_ => CKCD, &
    CKMJ_ => CKMJ, &
    LJZZB1_ => LJZZB1, &
    LJZZB2_ => LJZZB2, &
    MXZC_ => MXZC, &
    NCUT_ => NCUT, &
    YCUT_ => YCUT, &
    SFGYH_ => SFGYH, &
    JDJZ_   => JDJZ, &
    JDCSBS_ => JDCSBS, &
    JDGDBS_ => JDGDBS, &
    MHSJZ_ => MHSJZ, &
    MHSCC_ => MHSCC, &
    CSBS_ => CSBS, &
    GDBS_ => GDBS, &
    BJWD_ => BJWD

    implicit none
    integer i,j,m,nf,GrdNod(100)    !定义变量
    real*8 vctr(2:4)

    if(JSFS == 4) DTREAL = DTREAL_SDOF*LLYS/CKCD
    if(JSFS == 2 .and. (SSJBS > SSJBS0+1)) DTREAL = DTREAL_CSD *LLYS/CKCD
    if(JSFS == 1) DTREAL = DTREAL_UNSTD*LLYS/CKCD

    DTREAL_ = DTREAL
    TOTAL_TIME_ = TOTAL_TIME
    DCDDCS_ = DCDDCS
    FDCDDZS_= FDCDDZS
    XSJDDZS_NS_ = XSJDDZS_NS

    SFYCL_ = SFYCL
    NXJSLX_ = NXJSLX
    LLMHS_ = LLMHS
    LLYJ_ = LLYJ
    LLCHJ_ = LLCHJ
    LNS_ = LNS
    LLWD_ = LLWD
    BMWD_ = BMWD
    YFGSLX_ = YFGSLX
    YFPZCG_ = YFPZCG
    XZQLX_ = XZQLX
    XZQCS_VENK_ = XZQCS_VENK
    MXDSJSFF_ = MXDSJSFF
    BJWD_ = BJWD
    JDJZ_   = JDJZ
    JDCSBS_ = JDCSBS
    JDGDBS_ = JDGDBS
    MHSJZ_ = MHSJZ
    MHSCC_ = MHSCC
    CSBS_ = CSBS
    GDBS_ = GDBS
    DDZS_NS_ = DDZS_NS
    SJTJFF_ = SJTJFF
    CFL_NS_ = CFL_NS
    SLBZ_NS_ = SLBZ_NS
    ZLMX_TL_ = ZLMX_TL
    TLCLB_TL_ = TLCLB_TL
    TU0_TL_ = TU0_TL
    CFL_TL_ = CFL_TL
    JGBS_CZ_ = JGBS_CZ 
    JGBS_QDL_ = JGBS_QDL
    JGBS_LC_ = JGBS_LC
    JGBS_LCBC_ = JGBS_LCBC
    CKCD_ = CKCD
    CKMJ_ = CKMJ
    LJZZB1_ = LJZZB1
    LJZZB2_ = LJZZB2
    MXZC_ = MXZC
    NCUT_ = NCUT
    allocate(YCUT_(NCUT_))
    YCUT_(1:NCUT_) = YCUT(1:NCUT_)
    SFGYH_ = SFGYH

    end subroutine InfoTreat_GFSI2CFD
