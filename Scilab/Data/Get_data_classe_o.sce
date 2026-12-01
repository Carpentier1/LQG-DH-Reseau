function [Mto,Nto,Qto,Rto,mto,nto,qto,dto,Ato,Bto,Cto,...
          ctd,Moyd,Sigd,cte,Moye,Sige]= Get_data_classe_o(Data);

    // -----------------------------------------
    // Donnees d'une classe du probleme original
    // -----------------------------------------

    Mto  = Data(1);
    Nto  = Data(2);
    Qto  = Data(3);
    Rto  = Data(4);
    mto  = Data(5);
    nto  = Data(6);
    qto  = Data(7);
    dto  = Data(8);
    Ato  = Data(9);
    Bto  = Data(10);
    Cto  = Data(11);
    ctd  = Data(12);
    Moyd = Data(13);
    Sigd = Data(14);
    cte  = Data(15);
    Moye = Data(16);
    Sige = Data(17);

endfunction
