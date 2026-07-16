
!读取CFD程序的输入文件
! Mod By Su YD to include some extra inputs.
subroutine ReadInfo_CFD()
    use MODULE_GFSI
    use Module_CBT
    implicit none
    integer i    !定义变量

    open(1,file = './Input/InputCFD.dat')
    read(1,*) !来流条件
    read(1,*) SFZDC         ! 判断是否轴对称
    read(1,*) SFHXFY        ! 判断是否发生化学反应
    read(1,*) SFYCL
    read(1,*) NXJSLX
    read(1,*) LLMHS
    read(1,*) LLYJ
    read(1,*) LLCHJ
    read(1,*) LNS
    read(1,*) LLWD
    read(1,*) LLYQ
    read(1,*) BMWD
    read(1,*) !空间参数
    read(1,*) YFGSLX
    read(1,*) YFPZCG
    read(1,*) XZQLX
    read(1,*) XZQCS_VENK    !限制器常数
    read(1,*) MXDSJSFF
    read(1,*) !高马赫数计算
    read(1,*) BJWD 
    read(1,*) JDJZ
    read(1,*) JDCSBS
    read(1,*) JDGDBS
    read(1,*) MHSJZ
    read(1,*) MHSCC
    read(1,*) CSBS
    read(1,*) GDBS
    read(1,*) !时间参数
    read(1,*) SJTJFF
    read(1,*) CFL_NS
    read(1,*) SLBZ_NS
    read(1,*) !湍流模型的计算参数
    read(1,*) ZLMX_TL
    read(1,*) TLCLB_TL
    read(1,*) TU0_TL
    read(1,*) CFL_TL
    read(1,*) !是否解耦
    read(1,*) SFFL
    read(1,*) dT_max  
    read(1,*) dT_ratio
    read(1,*) eps_chem
    read(1,*) Min_Chem
    read(1,*) ChemJcb_Beta
    read(1,*) !后处理
    read(1,*) JGBS_CZ
    read(1,*) JGBS_QDL
    read(1,*) JGBS_LC
    read(1,*) JGBS_LCBC
    read(1,*) CKCD
    read(1,*) CKMJ 
    read(1,*) (LJZZB1(i), i = 2,4)    !力矩积分轴
    read(1,*) (LJZZB2(i), i = 2,4)
    read(1,*) MXZC
    read(1,*) NCUT
    allocate (YCUT(NCUT))
    read(1,*) (YCUT(i),i = 1,NCUT)    !展向截面位置
    read(1,*) SFGYH
    close(1)
end subroutine ReadInfo_CFD
