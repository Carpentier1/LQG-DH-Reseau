function [Mt,Nt,Rt,mt,nt,qt,zt,dt, ...
                   At,Bt,Ct,Wt,ct,Moy,Sig]= Get_data_classe_s(Data);

    // -------------------------------------------
    // Donnees d'une classe apres elimination de h
    // -------------------------------------------

    Mt  = Data(1);
    Nt  = Data(2);
    Rt  = Data(3);
    mt  = Data(4);
    nt  = Data(5);
    qt  = Data(6);
    zt  = Data(7);
    dt  = Data(8);
    At  = Data(9);
    Bt  = Data(10);
    Ct  = Data(11);
    Wt  = Data(12);
    ct  = Data(13);
    Moy = Data(14);
    Sig = Data(15);

endfunction
