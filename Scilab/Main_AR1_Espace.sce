// ========================================================
// Solution du probleme global LQG par dualisation spatiale
// avec multiplicateur  represente  par un processus AR(1).
//
// On resoud le probleme global en dualisant la contrainte
// reseau avec un multiplicateur de type AR(1), en mettant
// en oeuvre un algorithme de type Uzawa.  On utilise donc
// la formulation du probleme dans  laquelle les variables
// h (production HD) ont ete eliminees. On notera que l'on
// n'a pas utilise la decomposition naturelle du probleme
// induite par la dualisation de la contrainte reseau
//
// Les matrices d'etat dans le processus AR(1) doivent etre
// diagonales et les matrices de covariance des bruits sont
// supposees etre aussi diagonales (independance en espace)
// ========================================================

clear;

// ------------------
// Donnees generales
// -----------------

// Numero de fenetre graphique
numwin = 0;
// Mode accelere pour la simulation et l'affichage
//  -1 :    1000 scenarios de Monte carlo et pas de visualisation
//   0 :   10000 scenarios de Monte carlo
//   1 :  100000 scenarios de Monte carlo
//   2 : 1000000 scenarios de Monte carlo
modfast = 2;
// Generateur aleatoire
grand("setsd",123456789);
// Fonctions utiles
exec('Data/Get_data_global_o.sce');
exec('Data/Get_data_global_c.sce');
exec('Data/Get_data_global.sce');
exec('Data/Get_data_classe_o.sce');
exec('Data/Get_data_classe_c.sce');
exec('Data/Get_data_classe.sce');
exec('Riccatti_gene.sce');
exec('Simulation_AR1_MC.sce');
exec('Simulation_AR1_Bellman.sce');
exec('Visualisation.sce');

// ------------------------------------------
// Donnees du probleme global LQG avec reseau
// ------------------------------------------

// Parametres modificatifs des donnees
exec('Parametres.sce');
// Donnees du probleme original et elimination
// - donnees du probleme original
exec('Data/Data_probleme_o.sce');
// - donnees du probleme apres elimination de h
exec('Data/Data_probleme_c.sce');

// Diagonalite de la matrice de covariance des bruits
for d=1:D
    icl = Acl(d);
    Data = classe_c(icl);
    [Mtc,Ntc,Qtc,Rtc,mtc,ntc,qtc,ztc,dtc, ...
     Atc,Btc,Ctc,Wtc,ctc,Moy,Sig] = Get_data_classe_c(Data);
    if norm(Sig-diag(diag(Sig)))>0.00001 then
        printf('\n Non diagonal covariance matrix... \n');
        pause
    end
end

// -------------------------------------------
// Parametres de l'algorithme de gradient dual
// -------------------------------------------

// Demarrage a froid (0) ou a chaud (1)
wstart = 0;
// Demarrage a chaud avec prix deterministe (0) ou AR1 (1)
iniar1 = 0;
// Tolerance de convergence
tol = 0.00001;
// Composante du gradient prise en compte (1) ou pas(0)
actli = 1.0;
actxi = 1.0;
actXi = 1.0;
actOm = 1.0;
// Longueur des pas
if wstart==0 then
    pasli = 0.0005;
    pasxi = 0.0005;
    pasXi = 0.00002;
    pasOm = 0.00002;
else
    if iniar1==0 then
        // Cette initialisation a chaud ne fournit pas de bons resultats...
        pasli = 0.0005;
        pasxi = 0.0005;
        pasXi = 0.00002;
        pasOm = 0.00002;
    else
        // Poursuite du demarrage a froid
        pasli = 0.0005;
        pasxi = 0.0005;
        pasXi = 0.00002;
        pasOm = 0.00002;
    end
end
// Parametres
if wstart==0 then
    // - nombre d'iterations
    Niter = 1500;
    // - coefficients AR1 initiaux
    lambdaini = ones(nn,1);
    xi = ones(nn,T);
    xi(:,T) = zeros(nn,1);
    Xiv = 0.001 * ones(nn,1);
    Xi = diag(Xiv);
    Om = 0.005 * ones(nn,nw);
else
    if iniar1==0 then
        // - nombre d'iterations
        Niter = 500;
        // - resultats du cas deterministe
        load('Res/Prix-Lambda.res',"lambda");
        // - coefficients AR1 initiaux
        lambdaini = lambda(:,1);
        xi = zeros(nn,T);
        for t=1:T-1
            xi(:,t) = lambda(:,t+1);
        end
        xi(:,T) = zeros(nn,1);
        Xiv = 0.000 * ones(nn,1);
        Xi = diag(Xiv);
        Om =  0.000 * ones(nn,nw);
    else
        // - nombre d'iterations
        Niter = 1500;
        // - resultats du cas AR(1)
        load('Res/AR1-Lambda.res',"lambdaini","xi","Xiv","Om");
        Xi = diag(Xiv);
    end
end
// Table des resultats de l'algorithme
algoar1 = zeros(Niter,3);

// -------------------------------------------
// Iterations de l'algorithme de gradient dual
// -------------------------------------------

for iter=1:Niter

    // Initialisation du probleme reseau
    //
    // - fonctions de Bellman et feedbacks
    BquaNfrak = list();
    BlinNfrak = list();
    BconNfrak = list();
    Feedv = list();
    feedv = list();
    for t=1:T+1
        BquaNfrak(t) = zeros(nn,nn);
        BlinNfrak(t) = zeros(nn,1);
        BconNfrak(t) = 0.0;
    end
    for t=1:T
        Feedv(t) = zeros(nv,nn);
        feedv(t) = zeros(nv,1);
    end
    // - fonction de Bellman a l'instant final
    PN = zeros(nn,nn);
    pN = zeros(nn,1);
    rN = 0.0;
    BquaNfrak(T+1) = PN;
    BlinNfrak(T+1) = pN;
    BconNfrak(T+1) = rN;
    // - initialisation de la recurrence pour les gradients / xi 
    kappaN = list();
    deltaN = list();
    for t=1:T
        kappaN(t) = zeros(nn,nn);
        deltaN(t) = zeros(nn,1);
    end
    // - initialisation de la recurrence pour les gradients / Xi
    kappaNhat = zeros(nn,nn);
    deltaNhat = zeros(nn,1);
    thetaNhat = zeros(nn,nn);
    epsilNhat = zeros(nn,1);
    // - initialisation de la recurrence pour les gradients / Omega
    deltaNtilde = zeros(nn,nw);

    // Initialisation du probleme aux noeuds
    //
    // - fonctions de Bellman et feedbacks
    Bquafrak = list();
    Blinfrak = list();
    Bconfrak = list();
    Feedu = list();
    feedu = list();
    Feedphi = list();
    feedphi = list();
    for t=1:T+1
        Bquafrak(t) = zeros(nx+nn,nx+nn);
        Blinfrak(t) = zeros(nx+nn,1);
        Bconfrak(t) = 0.0;
    end
    for t=1:T
        Feedu(t) = zeros(nu,nx+nn);
        feedu(t) = zeros(nu,1);
        Feedphi(t) = zeros(nphi,nx+nn);
        feedphi(t) = zeros(nphi,1);
    end
    // - fonction de Bellman a l'instant final
    P = [ MT zeros(nx,nn) ; zeros(nn,nx) zeros(nn,nn) ];
    p = [ mT ; zeros(nn,1) ];
    r = dT;
    Bquafrak(T+1) = P;
    Blinfrak(T+1) = p;
    Bconfrak(T+1) = r;
    // - initialisation de la recurrence pour les gradients / xi 
    zeta = list();
    kappa = list();
    delta = list();
    for t=1:T
        zeta(t) = zeros(nn,nx);
        kappa(t) = zeros(nn,nn);
        delta(t) = zeros(nn,1);
    end
    // - initialisation de la recurrence pour les gradients / Xi
    zetahat = zeros(nn,nx);
    kappahat =  zeros(nn,nn);
    deltahat = zeros(nn,1);
    etahat = zeros(nn,nx);
    thetahat = zeros(nn,nn);
    epsilhat = zeros(nn,1);
    // - initialisation de la recurrence pour les gradients / Omega
    deltatilde = zeros(nn,nw);

    // Recursion temporelle sur les blocs
    //
    for d=D:-1:1
        // - donnees propres au bloc
        icl = Acl(d);
        Data = classe_c(icl);
        [Mtc,Ntc,Qtc,Rtc,mtc,ntc,qtc,ztc,dtc, ...
         Atc,Btc,Ctc,Wtc,ctc,Moy,Sig] = Get_data_classe_c(Data);
        // - recursion temporelle sur les pas de temps du bloc
        for h=TD(d):-1:1
            t = TDi(d) + h - 1;
            //
            // (a) resolution du probleme reseau
            //
            // . calcul de Riccati sur un pas de temps
            PNnew = (Xi'*PN*Xi) - (Z*inv(Qtc)*Z');
            pNnew = (Xi'*PN*xi(:,t)) + (Xi'*pN);
            rNnew = (0.5*xi(:,t)'*PN*xi(:,t)) + ...
                    (0.5*trace(Sig*Om'*PN*Om)) + ...
                    (pN'*xi(:,t)) + rN;
            Vnew = inv(Qtc) * Z';
            vnew = zeros(nv,1);
            // . stockage des fonctions de Bellman et des feedbacks
            BquaNfrak(t) = PNnew;
            BlinNfrak(t) = pNnew;
            BconNfrak(t) = rNnew;
            Feedv(t) = Vnew;
            feedv(t) = vnew;
            // . coefficients du gradient / xi
            for tau=1:T
                if tau==t then
                    deltaN(tau) = (PN*xi(:,t)) + pN;
                    kappaN(tau) = (PN*Xi);
                else
                    deltaN(tau) = (kappaN(tau)*xi(:,t)) + deltaN(tau);
                    kappaN(tau) = (kappaN(tau)*Xi);
                end
            end
            // . coefficients du gradient / Xi
            chiNhat = (Om.*(kappaNhat*Om)) * diag(Sig);
            epsilNhat = (diag(xi(:,t))* ...
                         ((kappaNhat*xi(:,t))+deltaNhat)) + ...
                         chiNhat + (thetaNhat*xi(:,t)) + epsilNhat;
            thetaNhat = (diag(xi(:,t))*kappaNhat*Xi) + ...
                        (thetaNhat*Xi);
            deltaNhat = (PN*xi(:,t)) + pN + ...
                        (Xi*((kappaNhat*xi(:,t))+deltaNhat));
            kappaNhat = (PN*Xi) + (Xi*kappaNhat*Xi);
            // . coefficients du gradient / Omega
            deltaNtilde = deltaNtilde + (PN*Om*Sig);
            // . mise a jour pour le pas de temps suivant
            PN = PNnew;
            pN = pNnew;
            rN = rNnew;
            //
            // (b) resolution du probleme aux noeuds
            //
            // . mise des donnees sous forme standard
            Mfrak = [ Mtc zeros(nx,nn) ; zeros(nn,nx) zeros(nn,nn) ];
            Nfrak = [ Ntc zeros(nu,nphi) ; zeros(nphi,nu) Rtc ];
            Sfrak = [ zeros(nx,nu) zeros(nx,nphi) ; ...
                       zeros(nn,nu) eye(nn,nphi) ];
            mfrak = [ mtc(:,h) ; zeros(nn,1) ];
            nfrak = [ ntc(:,h) ; qtc(:,h) ];
            Afrak = [ Atc zeros(nx,nn) ; zeros(nn,nx) Xi ];
            Bfrak = [ Btc Ctc ; zeros(nn,nu+nphi) ];
            Wfrak = [ Wtc ; Om ];
            cfrak = [ ctc(:,h) ; xi(:,t) ];
            // . calcul de Riccatti sur un pas de temps
            [Pnew,pnew,rnew,Gnew,gnew]= ...
                  Riccatti_gene(Mfrak,Nfrak,Sfrak, ...
                                mfrak,nfrak,ztc(:,h),dtc(:,h), ...
                                Afrak,Bfrak,Wfrak,cfrak,Sig,P,p,r);
            // . formattage des resultats
            Unew = Gnew(1:nu,:);
            unew = gnew(1:nu);
            Phinew = Gnew(nu+1:nu+nphi,:);
            phinew = gnew(nu+1:nu+nphi);
            // . stockage des fonctions de Bellman et des feedbacks
            Bquafrak(t) = Pnew;
            Blinfrak(t) = pnew;
            Bconfrak(t) = rnew;
            Feedu(t) = Unew;
            feedu(t) = unew;
            Feedphi(t) = Phinew;
            feedphi(t) = phinew;
            // . fonctions de Bellman et feedbacks par blocs
            Pxx = P(1:nx,1:nx);
            Pxl = P(1:nx,nx+1:nx+nn);
            Pll = P(nx+1:nx+nn,nx+1:nx+nn);
            px = p(1:nx);
            pl = p(nx+1:nx+nn);
            Gux = Unew(1:nu,1:nx);
            Gul = Unew(1:nu,nx+1:nx+nn);
            Gphix = Phinew(1:nphi,1:nx);
            Gphil = Phinew(1:nphi,nx+1:nx+nn);
            gu = unew;
            gphi = phinew;
            // . matrices et vecteurs utiles
            Fx = Atc + (Btc*Gux) + (Ctc*Gphix);
            Fl = (Btc*Gul) + (Ctc*Gphil);
            Bgc = (Bfrak*gnew) + cfrak;
            // . coefficients du gradient / xi
            for tau=1:T
                if tau==t then
                    delta(tau) = ([Pxl' Pll]*Bgc) + pl;
                    kappa(tau) = (Pxl'*Fl) + (Pll*Xi);
                    zeta(tau)  = (Pxl'*Fx);
                else
                    delta(tau) = ([zeta(tau) kappa(tau)]*Bgc) + delta(tau);
                    kappa(tau) = (zeta(tau)*Fl) + (kappa(tau)*Xi);
                    zeta(tau)  = (zeta(tau)*Fx);
                end
            end
            // . coefficients du gradient / Xiv
            chihat = (Om.*([zetahat kappahat]*Wfrak)) * diag(Sig);
            epsilhat = (diag(xi(:,t))* ...
                        (([zetahat kappahat]*Bgc)+deltahat)) + chihat + ...
                        ([etahat thetahat]*Bgc) + epsilhat;
            thetahat = (diag(xi(:,t))*((zetahat*Fl)+(kappahat*Xi))) + ...
                       (etahat*Fl) + (thetahat*Xi);
            etahat   = (diag(xi(:,t))*zetahat*Fx) + (etahat*Fx);
            deltahat = ([Pxl' Pll]*Bgc) + pl + ...
                       (Xi*([zetahat kappahat]*Bgc)) + ...
                       (Xi*deltahat);
            kappahat = (Pxl'*Fl) + (Pll*Xi) + ...
                       (Xi*zetahat*Fl) + (Xi*kappahat*Xi);
            zetahat  = (Pxl'*Fx) + (Xi*zetahat*Fx);
            // . coefficients du gradient / Omega
            deltatilde = deltatilde + ([Pxl' Pll]*Wfrak*Sig);
            // . mise a jour pour le pas de temps precedent
            P = Pnew;
            p = pnew;
            r = rnew;
            Pxx = P(1:nx,1:nx);
            Pxl = P(1:nx,nx+1:nx+nn);
            Pll = P(nx+1:nx+nn,nx+1:nx+nn);
            px = p(1:nx);
            pl = p(nx+1:nx+nn);
        end
    end
    // Cout du probleme reseau
    costRes = (0.5*lambdaini'*PN*lambdaini) + (pN'*lambdaini) + rN;
    // Cout du probleme aux noeuds
     xinip = [ xini ; lambdaini ];
    costBel = (0.5*xinip'*P*xinip) + (p'*xinip) + r;
    // Cout du probleme dual
    costDua = costBel + costRes;
    // Calcul des gradients
    gradli = zeros(nn,1);
    gradxi = zeros(nn,T);
    gradXiv = zeros(nn,1);
    gradOm = zeros(nn,nw);
    // - gradient / lambdaini
    contliN =(PN*lambdaini) + pN;
    contli = (Pxl'*xini) + (Pll*lambdaini) + pl;
    gradli = contliN + contli;
    // - gradient / xi
    for t=1:T
        contxiN =  (kappaN(t)*lambdaini) + deltaN(t);
        contxi = (zeta(t)*xini) + (kappa(t)*lambdaini) + delta(t);
        gradxi(:,t) = contxiN + contxi;
    end
    // - gradient / Xi
    contXiN = (diag(lambdaini)* ...
              ((kappaNhat*lambdaini)+deltaNhat)) + ...
              (thetaNhat*lambdaini) + epsilNhat;
    contXi = (diag(lambdaini)* ...
             ((zetahat*xini)+(kappahat*lambdaini)+deltahat)) + ...
             (etahat*xini) + (thetahat*lambdaini) + epsilhat;
    gradXiv = contXiN + contXi;
    // - gradient / Omega
    contOmN = deltaNtilde;
    contOm = deltatilde;
    gradOm = contOmN + contOm;
    // - norme du gradient
    normgrad = (actli*norm(gradli)) + (actxi*norm(gradxi)) + ...
               (actXi*norm(gradXiv)) + (actOm*norm(gradOm));
    // Stockage et affichage de l'iteration
    algoar1(iter,:) = [ iter costDua normgrad];
    printf('\n Iteration %i - Cout dual: %f - Gradient: %f', ...
           iter,costDua,normgrad);
    // Test d'arret
    if normgrad<=tol then
        Niterf = iter;
        printf(' Convergence !\n');
        break;
    end
    // Mise a jour des parametres du multiplicateur
    lambdaini = lambdaini + (actli*pasli*gradli);
    for t=1:T
        xi(:,t) = xi(:,t) + (actxi*pasxi*gradxi(:,t));
    end
    Xiv = Xiv + (actXi*pasXi*gradXiv);
    Xi = diag(Xiv);
    Om = Om + (actOm*pasOm*gradOm);
end
// Ecriture du cout dual
printf('\nBellman lower bound   : %.3f\n',costDua);
// Sauvegarde des coefficients du multiplicateur
save('Res/AR1-Lambda.res',"lambdaini","xi","Xiv","Om");

// -----------------
// Simulation finale
// -----------------

// Simulation de type Monte carlo
//
// Alors que la resolution du probleme a ete faite a l'aide
// de la formulation apres  elimination de h, la simulation
// se fait sur la formulation apres elimination de h et phi
exec('Data/Data_probleme.sce');

// On effectue la simulation a l'aide des resultats  obtenus
// lors de la recursion de Riccatti : on enchaine les pas de
// temps  le long de scenarios de bruit, en  propageant d'un
// pas de temps a l'autre l'etat du systeme. Le calcul de la
// commande  optimale se fait en minimisant la somme du cout
// instantane  et du cout futur  donne par Bellman du pas de
// temps  suivant (typsim = 1). Dans ce probleme par dualite
// il n'est pas  possible d'utiliser les feedbacks  optimaux
// calcules  lors de l'algorithme  de Uzawa (typsim = 0) car
// ce sont les controles (u,phi) et non les controles (u,v).
// De plus, les fonctions de Bellman dependent de l'etat qui
// incorpore le multiplicateur lambda.

// - type de la simulation
typsim = 1;
// - parametres de Monte Carlo et affichage
if modfast==2 then
    Nsim = 1000001;
    Ninc = 100000;
    viewsim = 1;
elseif modfast==1 then
    Nsim = 100001;
    Ninc = 10000;
    viewsim = 1;
elseif modfast==0 then
    Nsim = 10001;
    Ninc = 1000;
    viewsim = 1;
else
    Nsim = 1001;
    Ninc = 100;
    viewsim = 0;
end

// - simulation proprement dite
[costSim,ectSim,listx,listu,listv,listw,trajc, ...
 listFU,listFu,listFV,listFv] = ...
         Simulation_ar1_MC(Nsim,Ninc,Bquafrak,Blinfrak,Bconfrak, ...
                           T,D,TD,Acl,nx,nu,nv,xini,MT,mT,dT, ...
                           classe,lambdaini,xi,Xi,Om);
// - affichage de l'intervalle de confiance 95% du cout
p95Sim = 1.96 *(ectSim/(sqrt(Nsim)));
printf('Monte Carlo simulation: %.3f +/- %.3f\n',costSim,p95Sim);

// Trajectoires des variables du probleme original
// - vecteur des moyennes des bruits
ctt = [];
for d=1:D
    icl = Acl(d);
    Data = classe_o(icl);
    [Mto,Nto,Qto,Rto,mto,nto,qto,dto,Ato,Bto,Cto, ...
     ctd,Moyd,Sigd,cte,Moye,Sige] = Get_data_classe_o(Data);
    ctt = [ ctt ; ctd' cte' ];
end
// - trajectoires des flux aux noeuds phi
listphi = list();
for t=1:T
    vt = listv(t);
    phit = Z *vt;
    listphi(t) = phit;
end
// - trajectoires des commandes HD h
listh = list();
for t=1:T
    ut = listu(t);
    wt = listw(t)
    wte = wt(nx+1:nx+nc,:)
    phit = listphi(t);
    cte = ctt(t,nx+1:nx+nc);
    listh(t) = diag(cte)*ones(nc,Nsim) + wte - phit -(Y*ut) ;
end

// Visualisation
[numwin] = Visualisation(numwin,viewsim,Nsim,Ninc,T, ...
                         listx,listu,listh,listphi,listv, ...
                         listw,trajc,ctt);

// Simulation de type Bellman
// Les matrices et les vecteurs definissant les feedbacks en u et v
// (listFU, listFu, listFV, listFv) sont calcules par la simulation
// de type Monte Carlo, independamment du nombre de trajectoires du
// bruit. Ces feedbacks dependent de l'etat du systeme, augmente de
// du multiplicateur.
[costSimBel]=Simulation_ar1_Bellman(listFU,listFu,listFV,listFv, ...
                                    T,D,TD,Acl,nx,nu,nv,xini,MT,mT,dT, ...
                                    classe,lambdaini,xi,Xi,Om);
// - affichage du cout
printf('Bellman simulation    : %.3f\n',costSimBel);

// ----------------------
// Stockage des resultats
// ----------------------

// Parametres modificatifs du probleme
bruitar1 = grandbruit;
finalar1 = grandfin;
netwkar1 = grandres;
paramar1 = [ bruitar1 ; finalar1 ; netwkar1 ];
// Type du bruit
modar1 = modfast;
// Couts
costar1 = [ costDua ; costSimBel ; ...
             costSim ; costSim-p95Sim ; costSim+p95Sim ];
// Fonctions de Bellman
BquadNar1 = BquaNfrak;
BlineNar1 = BlinNfrak;
BconsNar1 = BconNfrak;
Bquadar1 = Bquafrak;
Blinear1 = Blinfrak;
Bconsar1 = Bconfrak;
// Feedbacks
Feedvar1 = Feedv;
feedvar1 = feedv;
Feeduar1 = Feedu;
feeduar1 = feedu;
Feedphiar1 = Feedphi;
feedphiar1 = feedphi;
save('Res/AR1.res',"paramar1","modar1","costar1", ...
                    "BquadNar1","BlineNar1","BconsNar1", ...
                    "Bquadar1","Blinear1","Bconsar1", ...
                    "Feedvar1","feedvar1", ...
                    "Feeduar1","feeduar1","Feedphiar1","feedphiar1");

// ---------------------------------------
// Comparaisons avec la resolution globale
// ---------------------------------------

if isfile('Res/Global.res') then
    // Resultats de la resolution globale
    load('Res/Global.res');
    bruitglob = paramglob(1);
    if bruitglob==bruitar1 then
        // Ecart relatif avec le cout optimal du probleme
        //
        // La theorie prevoit que la borne inferieure fournie
        // par la recursion de Bellman et le cout  optimal du
        // differe d'une quantite que l'on sait  calculer. On
        // ici ce calcul.
        GapOpt = 0.0; 
        GapRes = 0.0; 
        GapNod = 0.0; 
        for d=1:D
            // - donnees propres au bloc temporel
            icl = Acl(d);
            Data = classe(icl);
            [Mt,Nt,Qt,mt,nt,qt,zt,dt, ...
             At,Bt,Ct,Wt,ct,Moy,Sig] = Get_data_classe(Data);
            for h=1:TD(d)
                t = TDi(d) + h - 1;
                WW = [ Wt ; Om];
                GapOpt = GapOpt + (0.5*trace(Sig*Wt'*Bquadglob(t+1)*Wt));
                GapRes = GapRes + (0.5*trace(Sig*Om'*BquadNar1(t+1)*Om));
                GapNod = GapNod + (0.5*trace(Sig*WW'*Bquadar1(t+1)*WW));
            end
        end
        Gap = GapRes + GapNod -  GapOpt;
        // Ce ratio represente le pourcentage d'incertitude
        // non explique par la methode de decomposition.
        costDet = costglob(1);
        costOpt = costglob(2);
        ratio = (costDua-costOpt) / (costOpt-costDet);
        printf('\n Gap on the Bellman values');
        printf('\n - Bellman lower bound: %.3f',costDua);
        printf('\n - Optimal cost       : %.3f',costOpt);
        printf('\n - Observed gap       : %.3f',costDua-costOpt);
        printf('\n - Theoretical gap    : %.3f',Gap);
        printf('\n - Relative ratio (%%) : %.2f\n',ratio*100);
    else
        disp('Noise incompatibility with global resolution');
    end
else
    disp('Global resolution results unavailable');
end

// ===========
// Fin du code
// ===========
