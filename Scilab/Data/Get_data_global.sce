function [nx,nu,nwd,nwe,nw,nv, ...
          xini,MT,mT,dT,classes]=Get_data_global(Data);

    // -----------------------------------------------------
    // Donnees globales du probleme apres elimination de phi
    // -----------------------------------------------------

    // Cette acquisition ne porte que sur les donnees (hors classe
    // de periodicite) qui sont susceptibles d'etre modifiees, par
    // exemple apres elimination, ou dans un sous-probleme issu de
    // la decomposition en espace

    nx      = Data(1);
    nu      = Data(2);
    nwd     = Data(3);
    nwe     = Data(4);
    nw      = Data(5);
    nv      = Data(6);
    xini    = Data(7);
    MT      = Data(8);
    mT      = Data(9);
    dT      = Data(10);
    classes = Data(11);

endfunction

