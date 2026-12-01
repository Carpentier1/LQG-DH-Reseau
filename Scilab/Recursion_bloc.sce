function [Bquad,Bline,Bcons,Feedn,feedn,costBel]= ...
                Recursion_bloc(T,D,Acl,Param_intra,MT,mT,dT,xini)

// --------------------------------------
// Recursion de Bellman par bloc temporel
// --------------------------------------

// Initialisation
Bquad = list();
Bline = list();
Bcons = list();
Feedn = list();
feedn = list();
for d=1:D+1
    Bquad(d) = 0;
    Bline(d) = 0;
    Bcons(d) = 0;
end
for d=1:D
    Feedn(d) = 0;
    feedn(d) = 0;
end
// Fonction de Bellman a l'instant final des blocs
PP = MT;
invPP = inv(PP);
pi = mT;
rho = dT;
Bquad(D+1) = PP;
Bline(D+1) = pi;
Bcons(D+1) = rho;
// Recursion de Bellman sur les blocs
for d=D:-1:1
    // - classe de periodicite du bloc temporel d
    icl = Acl(d);
    // - resultats de Riccati correspondant a la classe
    Data = Param_intra(icl);
    P = Data(1);
    theta = Data(2);
    kappa = Data(3);
    Ksi = Data(4);
    ksi = Data(5);
    epsilon = Data(6);
    // - elements pour le calcul de Bellman
    Ksibar = Ksi - invPP;
    ksibar = ksi + (invPP*pi);
    epsilonbar = epsilon - (0.5*pi'*invPP*pi) + rho;
    invKsibar = inv(Ksibar);
    PPnew = P - (theta*invKsibar*theta');
    pinew = kappa - (theta*invKsibar*ksibar);
    rhonew = epsilonbar - (0.5*ksibar'*invKsibar*ksibar);
    // - fonctions de Bellman et feedback nu
    Bquad(d) = PPnew;
    Bline(d) = pinew;
    Bcons(d) = rhonew;
    Feedn(d) = - (invKsibar*theta');
    feedn(d) = - (invKsibar*ksibar);
    // - mise a jour pour le bloc precedent
    PP = PPnew;
    invPP = inv(PP);
    pi = pinew;
    rho = rhonew;
    // Test de symetrie de la matrice PP
    deltaPP = norm(PPnew-PPnew','fro');
    if deltaPP>=1.0e-05 then
        printf(' *SPP*');
        PPnew = (PPnew+PPnew') / 2.0;
    end
end
// Cout de Bellman a l'instant initial
costBel = (0.5*xini'*PP*xini) + (pi'*xini) + rho;

endfunction
