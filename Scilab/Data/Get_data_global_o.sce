function [nx,nu,nh,nc,nwd,nwe,nw,nphi,nv, ...
          xini,MT,mT,dT,classes]=Get_data_global_o(Data);

    // -----------------------------------------------------
    // Acquisition des donnees globales du probleme original
    // -----------------------------------------------------

    // Cette acquisition ne porte que sur les donnees (hors classe
    // de periodicite) qui sont susceptibles d'etre modifiees, par
    // exemple apres elimination, ou dans un sous-probleme issu de
    // la decomposition en espace

    nx      = Data(1);
    nu      = Data(2);
    nh      = Data(3);
    nc      = Data(4);
    nwd     = Data(5);
    nwe     = Data(6);
    nw      = Data(7);
    nphi    = Data(8);
    nv      = Data(9);
    xini    = Data(10);
    MT      = Data(11);
    mT      = Data(12);
    dT      = Data(13);
    classes = Data(14);

endfunction
