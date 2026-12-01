function [numwin]=Visualisation(numwin,viewsim,Nsim,Ninc,T, ...
                                listx,listu,listh,listphi,listv, ...
                                listw,trajc,ctt)

// --------------------------------------------
// Visualisation des resultats d'une simulation
// --------------------------------------------

if viewsim>=1 then
    // Trajectoires des etats
    numwin = numwin + 1;
    scf(numwin);
    clf();
    for nsim=1:Ninc:Nsim
        trajx = [];
        for t=1:T+1
            xt = listx(t);
            trajx = [ trajx ; xt(:,nsim)' ];
        end
        plot2d([0:T],trajx,leg="x1@x2@x3@x4");
    end
    xgrid;
    xtitle('Etats');
    // Trajectoires des commandes DH
    numwin = numwin + 1;
    scf(numwin);
    clf();
    for nsim = 1:Ninc:Nsim
        traju = [];
        for t=1:T
            ut = listu(t);
            traju = [ traju ; ut(:,nsim)' ];
        end
        plot2d([0:T-1],traju,leg="u1@u2@u3@u4");
    end
    xgrid;
    xtitle('Commandes DH');
    // Trajectoires des commandes HD
    numwin = numwin + 1;
    scf(numwin);
    clf();
    for nsim = 1:Ninc:Nsim
        trajh = [];
        for t=1:T
            ht = listh(t);
            trajh = [ trajh ; ht(:,nsim)' ];
        end
        plot2d([1:T],trajh,leg="h1@h2@h3@h4");
    end
    xgrid;
    xtitle('Commandes HD');
    // Trajectoires des flux aux noeuds
    numwin = numwin + 1;
    scf(numwin);
    clf();
    for nsim = 1:Ninc:Nsim
        trajphi = [];
        for t=1:T
            phit = listphi(t);
            trajphi = [ trajphi ; phit(:,nsim)' ];
        end
        plot2d([1:T],trajphi,leg="phi1@phi2@phi3");
    end
    xgrid;
    xtitle('Flux aux noeuds');
    // Trajectoires des flux aux arcs
    numwin = numwin + 1;
    scf(numwin);
    clf();
    for nsim = 1:Ninc:Nsim
        trajv = [];
        for t=1:T
            vt = listv(t);
            trajv = [ trajv ; vt(:,nsim)' ];
        end
        plot2d([1:T],trajv,leg="v1@v2@v3");
    end
    xgrid;
    xtitle('Flux aux arcs');
    // Trajectoires des bruits
    numwin = numwin + 1;
    scf(numwin);
    clf();
    for nsim = 1:Ninc:Nsim
        trajw = [];
        for t=1:T
            wt = listw(t);
            trajw = [ trajw ; wt(:,nsim)' ];
        end
        plot2d([1:T],ctt+trajw,leg="wd1@wd2@wd3@wd4@we1@we2@we3");
    end
    xgrid;
    xtitle('Aleas');
    // Trajectoires des couts
    numwin = numwin + 1;
    scf(numwin);
    clf();
    for nsim = 1:Ninc:Nsim
        plot2d([0:T],trajc(nsim,:),leg="cout");
    end
    xgrid;
    xtitle('Couts');
end

endfunction
