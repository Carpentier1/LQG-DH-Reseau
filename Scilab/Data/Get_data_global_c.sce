function [nx,nu,nwd,nwe,nw,nphi,nv, ...
          xini,MT,mT,dT,classes]=Get_data_global_c(Data);

    // -------------------------------------------------------
    // Acquisition des donnees globales apres elimination de h
    // -------------------------------------------------------

    // Cette acquisition ne porte que sur les donnees (hors classe
    // de periodicite) qui sont susceptibles d'etre modifiees, par
    // exemple apres elimination, ou dans un sous-probleme issu de
    // la decomposition en espace

    nx      = Data(1);
    nu      = Data(2);
    nwd     = Data(3);
    nwe     = Data(4);
    nw      = Data(5);
    nphi    = Data(6);
    nv      = Data(7);
    xini    = Data(8);
    MT      = Data(9);
    mT      = Data(10);
    dT      = Data(11);
    classes = Data(12);

endfunction

