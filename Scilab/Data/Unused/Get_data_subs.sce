function [nx,nu,nwd,nwe,nw,nphi, ...
                xini,MT,mT,dT,classe]=Get_data_subs(Data);

    // ----------------------------------------------
    // Donnees d'un sous-probleme apres decomposition
    // ----------------------------------------------

    nx      = Data(1);
    nu      = Data(2);
    nwd     = Data(3);
    nwe     = Data(4);
    nw      = Data(5);
    nphi    = Data(6);
    xini    = Data(7);
    MT      = Data(8);
    mT      = Data(9);
    dT      = Data(10);
    classe  = Data(11);

endfunction
