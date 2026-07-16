    !写给GM计算的参数
    subroutine InfoTreat_GM
    use MODULE_GFSI
    use MODULE_GRID, only: &
    SCWGFF_ => SCWGFF, &
    KJWS_ => KJWS , &
    WGTSZS_ => WGTSZS, &
    JDZS2_ => JDZS2, &
    WGZS2_ => WGZS2, &
    MZS2_ => MZS2, &
    WGSYMXH2_ => WGSYMXH2, &
    WGSYJDXH2_ => WGSYJDXH2, &
    MSYJDXH2_ => MSYJDXH2, &
    JDZS_ => JDZS, &
    WGZS_ => WGZS, &
    MZS_ => MZS, &
    ZB_JD_ => ZB_JD, &
    ZB_JD0_ => ZB_JD0, &
    SFKY_WG_ => SFKY_WG, &
    WGSYMXH_ => WGSYMXH, &
    WGSYM_ => WGSYM, &
    MSYJDXH_ => MSYJDXH, &
    MSYJD_ => MSYJD, &
    MLJWG_ => MLJWG, &
    WGSYJDXH_ => WGSYJDXH, &
    WGSYJD_ => WGSYJD, &
    NIN_ => NIN, &
    JDLJWGXH_ => JDLJWGXH, &
    JDLJWG_ => JDLJWG, &
    WGSYLJ_ => WGSYLJ, &
    SFKY_M_ => SFKY_M, &
    JDSX_ => JDSX
    implicit none
    integer i,k,m,nf    !定义变量

    !设置基本网格处理信息
    SCWGFF_ = SCWGFF

    !续算第一步或者直接算第一步
    if(SSJBS == SSJBS0 + 1) then

        if(SFXS /= 0) then !续算

            open(1,file = './Input/XuSuan/grid.gm',form = 'unformatted')
            if(SCWGFF /= 0) open(2,file = './Input/grid0.gm',form = 'unformatted')

            read(1) KJWS_,WGTSZS_,JDZS2_,WGZS2_,MZS2_
            read(1) WGSYMXH2_,WGSYJDXH2_,MSYJDXH2_
            if(SCWGFF /= 0) read(2) KJWS_,WGTSZS_,JDZS2_,WGZS2_,MZS2_
            if(SCWGFF /= 0) read(2) WGSYMXH2_,WGSYJDXH2_,MSYJDXH2_
            close(1)
            if(SCWGFF /= 0) close(2)

            allocate (JDZS_(0:WGTSZS_),WGZS_(0:WGTSZS_),MZS_(0:WGTSZS_))  !分配内存
            allocate (WGSYJDXH_(0:WGZS2_),WGSYJD_(WGSYJDXH2_))
            allocate (WGSYMXH_(0:WGZS2_),WGSYM_(WGSYMXH2_),SFKY_WG_(WGZS2_),WGSYLJ_(WGSYMXH2_))  !分配内存
            allocate (SFKY_M_(MZS2_),MLJWG_(2,MZS2_))
            allocate (MSYJDXH_(0:MZS2_),MSYJD_(MSYJDXH2_))  !分配内存
            allocate (NIN_(JDZS2_),JDLJWGXH_(0:JDZS2_),JDLJWG_(WGSYJDXH2_))
            allocate (ZB_JD_(2:4,JDZS2_))  !分配内存
            allocate (ZB_JD0_(2:4,JDZS2_))  !分配内存

            !开始读取网格参数
            JDZS_(0) = 0; WGZS_(0) = 0; MZS_(0) = 0
            WGSYJDXH_(0) = 0; WGSYMXH_(0) = 0; MSYJDXH_(0) = 0 ; JDLJWGXH_(0) = 0
            open(1,file = './Input/XuSuan/grid.gm',form = 'unformatted')
            if(SCWGFF /= 0) open(2,file = './Input/grid0.gm',form = 'unformatted')
            read(1) KJWS_,WGTSZS_,JDZS2_,WGZS2_,MZS2_
            read(1) WGSYMXH2_,WGSYJDXH2_,MSYJDXH2_
            if(SCWGFF /= 0) read(2) KJWS_,WGTSZS_,JDZS2_,WGZS2_,MZS2_
            if(SCWGFF /= 0) read(2) WGSYMXH2_,WGSYJDXH2_,MSYJDXH2_

            read(1) (JDZS_(i),WGZS_(i),MZS_(i), i = 1,WGTSZS_)
            if(SCWGFF /= 0) read(2) (JDZS_(i),WGZS_(i),MZS_(i), i = 1,WGTSZS_)
            do i = 1,JDZS_(WGTSZS_)   !读取坐标
                read(1) ZB_JD_(:,i)
                if(SCWGFF /= 0) read(2) ZB_JD0_(:,i)
            enddo
            do m = 1,WGZS_(WGTSZS_)   !读取网格状态
                read(1) SFKY_WG_(m)
            enddo
            do m = 1,WGZS_(WGTSZS_)   !读取网格拓扑
                read(1) WGSYMXH_(m), (WGSYM_(i), i = WGSYMXH_(m-1)+1,WGSYMXH_(m))
            enddo
            do nf = 1,MZS_(WGTSZS_)   !读取面节点
                read(1) MSYJDXH_(nf), (MSYJD_(i), i = MSYJDXH_(nf-1)+1,MSYJDXH_(nf))
            enddo
            do nf = 1,MZS_(WGTSZS_)   !读取面连接网格
                read(1) MLJWG_(:,nf)
            enddo
            do m = 1,WGZS_(WGTSZS_)   !读取网格节点
                read(1) WGSYJDXH_(m), (WGSYJD_(i), i = WGSYJDXH_(m-1)+1,WGSYJDXH_(m))
            enddo

            close(1)
            if(SCWGFF /= 0) close(2)

        else                   !初算

            open(1,file = './Input/grid0.gm',form = 'unformatted')
            read(1) KJWS_,WGTSZS_,JDZS2_,WGZS2_,MZS2_
            read(1) WGSYMXH2_,WGSYJDXH2_,MSYJDXH2_
            close(1)

            allocate (JDZS_(0:WGTSZS_),WGZS_(0:WGTSZS_),MZS_(0:WGTSZS_))  !分配内存
            allocate (WGSYJDXH_(0:WGZS2_),WGSYJD_(WGSYJDXH2_))
            allocate (WGSYMXH_(0:WGZS2_),WGSYM_(WGSYMXH2_),SFKY_WG_(WGZS2_),WGSYLJ_(WGSYMXH2_))  !分配内存
            allocate (SFKY_M_(MZS2_),MLJWG_(2,MZS2_))
            allocate (MSYJDXH_(0:MZS2_),MSYJD_(MSYJDXH2_))  !分配内存
            allocate (NIN_(JDZS2_),JDLJWGXH_(0:JDZS2_),JDLJWG_(WGSYJDXH2_))
            allocate (ZB_JD_(2:4,JDZS2_))  !分配内存
    
            !开始读取网格参数
            JDZS_(0) = 0; WGZS_(0) = 0; MZS_(0) = 0
            WGSYJDXH_(0) = 0; WGSYMXH_(0) = 0; MSYJDXH_(0) = 0 ; JDLJWGXH_(0) = 0
            open(1,file = './Input/grid0.gm',form = 'unformatted')    !打开文件
            read(1) KJWS_,WGTSZS_,JDZS2_,WGZS2_,MZS2_
            read(1) WGSYMXH2_,WGSYJDXH2_,MSYJDXH2_
    
            read(1) (JDZS_(i),WGZS_(i),MZS_(i), i = 1,WGTSZS_)
            do i = 1,JDZS_(WGTSZS_)   !读取坐标
                read(1) ZB_JD_(:,i)
            enddo
            do m = 1,WGZS_(WGTSZS_)   !读取网格状态
                read(1) SFKY_WG_(m)
            enddo
            do m = 1,WGZS_(WGTSZS_)   !读取网格拓扑
                read(1) WGSYMXH_(m), (WGSYM_(i), i = WGSYMXH_(m-1)+1,WGSYMXH_(m))
            enddo
            do nf = 1,MZS_(WGTSZS_)   !读取面节点
                read(1) MSYJDXH_(nf), (MSYJD_(i), i = MSYJDXH_(nf-1)+1,MSYJDXH_(nf))
            enddo
            do nf = 1,MZS_(WGTSZS_)   !读取面连接网格
                read(1) MLJWG_(:,nf)
            enddo
            do m = 1,WGZS_(WGTSZS_)   !读取网格节点
                read(1) WGSYJDXH_(m), (WGSYJD_(i), i = WGSYJDXH_(m-1)+1,WGSYJDXH_(m))
            enddo
            
            allocate (ZB_JD0_(2:4,JDZS2_))  !分配内存
            ZB_JD0_ = ZB_JD_
            close(1)

        endif

    else
        !网格基本信息
        KJWS_ = KJWS
        WGTSZS_ = WGTSZS
        JDZS2_ = JDZS(WGTSZS)
        WGZS2_ = WGZS(WGTSZS)
        MZS2_ = MZS(WGTSZS)
        WGSYMXH2_ = WGSYMXH(WGZS(WGTSZS))
        WGSYJDXH2_ = WGSYJDXH(WGZS(WGTSZS))
        MSYJDXH2_ = MSYJDXH(MZS(WGTSZS))

        !分配内存+复制变量
        allocate (JDZS_(0:WGTSZS_),WGZS_(0:WGTSZS_),MZS_(0:WGTSZS_))
        JDZS_(0:WGTSZS_) = JDZS(0:WGTSZS_)
        WGZS_(0:WGTSZS_) = WGZS(0:WGTSZS_)
        MZS_(0:WGTSZS_) = MZS(0:WGTSZS_)

        allocate (WGSYJDXH_(0:WGZS2_),WGSYJD_(WGSYJDXH2_))
        WGSYJDXH_(0:WGZS2_) = WGSYJDXH(0:WGZS2_)
        WGSYJD_(1:WGSYJDXH2_) = WGSYJD(1:WGSYJDXH2_)

        allocate (WGSYMXH_(0:WGZS2_),WGSYM_(WGSYMXH2_),SFKY_WG_(WGZS2_),WGSYLJ_(WGSYMXH2_))  !分配内存
        WGSYMXH_(0:WGZS2_) = WGSYMXH(0:WGZS2_)
        WGSYM_(1:WGSYMXH2_) = WGSYM(1:WGSYMXH2_)
        SFKY_WG_(1:WGZS2_) = SFKY_WG(1:WGZS2_)
        WGSYLJ_(1:WGSYMXH2_) = WGSYLJ(1:WGSYMXH2_)

        allocate (SFKY_M_(MZS2_),MLJWG_(2,MZS2_))
        SFKY_M_(1:MZS2_) = 0
        MLJWG_(1:2,1:MZS2_) = MLJWG(1:2,1:MZS2_)

        allocate (MSYJDXH_(0:MZS2_),MSYJD_(MSYJDXH2_))  !分配内存
        MSYJDXH_(0:MZS2_) = MSYJDXH(0:MZS2_)
        MSYJD_(1:MSYJDXH2_) = MSYJD(1:MSYJDXH2_)

        allocate (NIN_(JDZS2_),JDLJWGXH_(0:JDZS2_),JDLJWG_(WGSYJDXH2_))
        NIN_(:) = 0; 
        JDLJWGXH_(0:JDZS2_) = JDLJWGXH(0:JDZS2_)
        JDLJWG_(1:WGSYJDXH2_) = JDLJWG(1:WGSYJDXH2_)
        
        allocate(ZB_JD_(2:4,JDZS2_))
        ZB_JD_(2:4,1:JDZS2_) = ZB_JD0(2:4,1:JDZS2_)   !GFSI中的ZB_JD0压根不是grid0.gm的坐标

        !初始网格GM始终保留
        !allocate(ZB_JD0_(2:4,JDZS2_))
        !ZB_JD0_(2:4,1:JDZS2_) = ZB_JD000(2:4,1:JDZS2_)
        
        !释放内存
        !deallocate (JDZS,WGZS,MZS,ZB_JD0)
        !deallocate (WGSYMXH,WGSYM,WGSYLJ,SFKY_WG,WGSYJDXH,WGSYJD)
        !deallocate (MLJWG,MSYJDXH,MSYJD,JDLJWGXH,JDLJWG)
        deallocate (JDZS_BJ,WGZS_BJ,JD_BJDYJD,WG_BJDYWG,WGSYJDXH_BJ,WGSYJD_BJ)
    endif
    
    allocate(JDSX_(0:JDZS2_))
    
    end subroutine InfoTreat_GM    !子程序结束
