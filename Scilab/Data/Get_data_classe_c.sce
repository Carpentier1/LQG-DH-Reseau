function [Mtc,Ntc,Qtc,Rtc,mtc,ntc,qtc,ztc,dtc, ...
          Atc,Btc,Ctc,Wtc,ctc,Moy,Sig]= Get_data_classe_c(Data);

    // -------------------------------------------
    // Donnees d'une classe apres elimination de h
    // -------------------------------------------

    Mtc  = Data(1);
    Ntc  = Data(2);
    Qtc  = Data(3);
    Rtc  = Data(4);
    mtc  = Data(5);
    ntc  = Data(6);
    qtc  = Data(7);
    ztc  = Data(8);
    dtc  = Data(9);
    Atc  = Data(10);
    Btc  = Data(11);
    Ctc  = Data(12);
    Wtc  = Data(13);
    ctc  = Data(14);
    Moy  = Data(15);
    Sig  = Data(16);

endfunction
