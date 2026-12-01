// ----------------------------
// Donnees du probleme original
// ----------------------------

// Facteur multiplicatif des bruits
//
// Sur le probleme en DH, prendre  des bruits plus grands
// (grandbruit=1) ne change pas grand-chose aux resultats
// des differentes methodes. Cette option semble inutile.
grandbruit = 1;
if grandbruit==0 then
    coefb = 1.0;
else
    coefb = 20.0194505;
end

// Horizon et blocs temporels
// --------------------------

// Horizon d'optimisation
T = 72;
// Nombre de blocs temporels
D = 3;
// Duree des blocs
TD = [ 24 24 24 ];
// Nombre de classes de periodicite
Ncl = 2;
// Affectation des blocs aux classes
Acl = [ 1 2 1 ];
// Duree des blocs par classe
TC = zeros(1,Ncl);
for icl=1:Ncl
    Tcl = 0;
    for d=1:D
        if Acl(d)==icl then
            if Tcl==0 then
                Tcl = TD(d);
            else
                if Tcl~=TD(d) then
                    disp('Data : durees de bloc incompatibles!');
                    pause
                end
            end
        end
    end
    TC(icl) = Tcl;
end
// Instants initial et final des blocs
TDi = zeros(D,1);
TDf = zeros(D,1);
t = 0;
for d=1:D
    TDi(d) = t +1;
    TDf(d) = t + TD(d);
    t = t + TD(d);
end

// Dimensions du probleme et des sous-problemes
// --------------------------------------------

// Dimensions du probleme global
//    - nx : taille de l'etat
//    - nu : taille de la commande DH
//    - nh : taille de la commande HD
//    - nc : nombre de contraintes d'equilibre
nx = 4;
nu = 4;
nh = 3;
nc = 3;
// Dimension des bruits
//   - nwd : taille du bruit de dynamique
//   - nwe : taille du bruit de demande
nwd = nx;
nwe = nc;
nw = nwd + nwe;
// Dimensions du reseau (arc, noeud) et matrice d'incidence
//   - na : nombre d'arcs
//   - nn : nombre de noeuds
na = 3;
nn = 3;
// Dimensions des variables de commande reseau
//   - nphi : taille de la commande de flux aux noeuds
//   - nv   : taille de la commande de flux aux arcs
nphi = nn;
nv   = na;
// Matrice d'incidence du reseau
Z = zeros(na,nn);
Z = [ -1 -1  0 ;  1  0 -1 ;  0  1  1 ];

// Nombre et dimensions des sous-problemes
// ---------------------------------------
// Le nombre de sous-systemes est egal
//    - au nombre de commandes HD
//    - au nombre de contraintes d'equilibre
//    - au nombre de noeud du reseau
// soit :  NLQG = nh = nc = nn
//

// Nombre de sous-problemes
NLQG = 3;
// Taille des sous-problemes
nxss = [ 1 2 1 ];
nuss = [ 1 2 1 ];
nwdss = [ 1 2 1 ];
nwess = [ 1 1 1 ];
nphiss = [ 1 1 1 ];
// Affection des commandes DH par sous-probleme
Y = [ 1 0 0 0 ; 0 1 1 0 ; 0 0 0 1 ];

// Etat initial et cout final
// --------------------------

// Etat initial
xini = [ 2.0 ; 4.0 ; 6.0 ; 8.0 ];
// Cout final et facteur multiplicatif
coefT = 10.0;
MT = coefT * ...
     [ 1.0  0.0  0.0  0.0 ; ...
       0.0  1.0  0.0  0.0 ; ...
       0.0  0.0  1.0  0.0 ; ...
       0.0  0.0  0.0  1.0 ];
mT = - MT * xini;
dT = 0.5 * xini' * MT *xini;

// Terme pour ajuster la valeur du cout a 1000
// -------------------------------------------

typdto = "DH";
if typdto=="DHD" then
    // Valeurs d'ajustement dans le cas DHD
    if grandbruit==0 then
        dtoaj = [  0.53816285 ];
    else
        dtoaj = [ -0.295170475 ];
    end
else
    // Valeurs d'ajustement dans le cas DH
    if grandbruit==0 then
        dtoaj = [  0.48191394 ];
    else
        dtoaj = [ -1.42124262 ];
    end
end

// Classes de periodicite
// ----------------------

classe_o = list();

//=============================//
// Classe de periodicite No. 1 //
//=============================//
icl = 1;
// Cout instantane
coeft = 1.0;
Mto = coeft * ...
      [ 0.10  0.00  0.00  0.00 ; ...
        0.00  0.10  0.00  0.00 ; ...
        0.00  0.00  0.10  0.00 ; ...
        0.00  0.00  0.00  0.10 ];
Nto = coeft * ...
      [ 0.10  0.00  0.00  0.00 ; ...
        0.00  0.10  0.00  0.00 ; ...
        0.00  0.00  0.10  0.00 ; ...
        0.00  0.00  0.00  0.10 ];
Qto = coeft * ...
      [ 0.01  0.00  0.00 ; ...
        0.00  0.01  0.00 ; ...
        0.00  0.00  0.01 ];
Rto = coeft * ...
      [ 0.01  0.00  0.00 ; ...
        0.00  0.01  0.00 ; ...
        0.00  0.00  0.01 ];
//
mto = - Mto * (xini/2);
mto = diag(mto) * ones(nx,TC(icl));
nto = [ 1.0 ; 0.5 ; 0.5 ; 0.7 ];
nto = diag(nto) * ones(nu,TC(icl));
qto = [ 1.5 ; 0.7 ; 1.0 ];
qto = diag(qto) * ones(nh,TC(icl));
dto = diag(dtoaj) * ones(1,TC(icl));
// Dynamique et bruit associe
Ato = [ 1.0  0.0  0.0  0.0 ; ...
        0.0  1.0  0.0  0.0 ; ...
        0.0  0.0  1.0  0.0 ; ...
        0.0  0.0  0.0  1.0 ];
Bto = [ -1.0   0.0   0.0   0.0 ; ...
         0.0  -1.0   0.0   0.0 ; ...
         0.0   1.0  -1.0   0.0 ; ...
         0.0   0.0   0.0  -1.0 ];
Cto = [  1.0   0.0   0.0 ; ...
         0.0   1.0   0.0 ; ...
         0.0   1.0   0.0 ; ...
         0.0   0.0   1.0 ];
ctd = [ 3.0 ; 1.0 ; 2.0 ; 4.0 ];
ctd = diag(ctd) * ones(nx,TC(icl));
Moyd = [ 0.0 ; 0.0 ; 0.0 ; 0.0 ];
Sigd = [ 0.1   0.0   0.0   0.0 ; ...
         0.0   0.1   0.0   0.0 ; ...
         0.0   0.0   0.1   0.0 ; ...
         0.0   0.0   0.0   0.1 ] * coefb;
// Contrainte d'equilibre et bruit associe
cte = [ 5.0 ; 7.0 ; 6.0 ];
cte = diag(cte) * ones(nc,TC(icl));
Moye = [ 0.0 ; 0.0 ; 0.0 ];
Sige = [ 0.1   0.0   0.0 ; ...
         0.0   0.1   0.0 ; ...
         0.0   0.0   0.1 ] * coefb;
// Ensemble des donnees de la classe
classe_o($+1) = list(Mto,Nto,Qto,Rto,mto,nto,qto,dto,Ato,Bto,Cto, ...
                     ctd,Moyd,Sigd,cte,Moye,Sige);

//=============================//
// Classe de periodicite No. 2 //
//=============================//
icl = 2;
// Cout instantane
coeft = 1.0;
Mto = coeft * ...
      [ 0.10  0.00  0.00  0.00 ; ...
        0.00  0.10  0.00  0.00 ; ...
        0.00  0.00  0.10  0.00 ; ...
        0.00  0.00  0.00  0.10 ];
Nto = coeft * ...
      [ 0.10  0.00  0.00  0.00 ; ...
        0.00  0.10  0.00  0.00 ; ...
        0.00  0.00  0.10  0.00 ; ...
        0.00  0.00  0.00  0.10 ];
Qto = coeft * ...
      [ 0.01  0.00  0.00 ; ...
        0.00  0.01  0.00 ; ...
        0.00  0.00  0.01 ];
Rto = coeft * ...
      [ 0.01  0.00  0.00 ; ...
        0.00  0.01  0.00 ; ...
        0.00  0.00  0.01 ];
//
mto = - Mto * (xini/2);
mto = diag(mto) * ones(nx,TC(icl));
nto = [ 0.5 ; 1.0 ; 1.0 ; 0.7 ];
nto = diag(nto) * ones(nu,TC(icl));
qto = [ 0.7 ; 1.5 ; 1.0 ];
qto = diag(qto) * ones(nh,TC(icl));
dto = diag(dtoaj) * ones(1,TC(icl));
// Dynamique et bruit associe
Ato = [ 1.0  0.0  0.0  0.0 ; ...
        0.0  1.0  0.0  0.0 ; ...
        0.0  0.0  1.0  0.0 ; ...
        0.0  0.0  0.0  1.0 ];
Bto = [ -1.0   0.0   0.0   0.0 ; ...
         0.0  -1.0   0.0   0.0 ; ...
         0.0   1.0  -1.0   0.0 ; ...
         0.0   0.0   0.0  -1.0 ];
Cto = [  1.0   0.0   0.0 ; ...
         0.0   1.0   0.0 ; ...
         0.0   1.0   0.0 ; ...
         0.0   0.0   1.0 ];
ctd = [ 3.0 ; 1.0 ; 2.0 ; 4.0 ];
ctd = diag(ctd) * ones(nx,TC(icl));
Moyd = [ 0.0 ; 0.0 ; 0.0 ; 0.0 ];
Sigd = [ 0.1   0.0   0.0   0.0 ; ...
         0.0   0.1   0.0   0.0 ; ...
         0.0   0.0   0.1   0.0 ; ...
         0.0   0.0   0.0   0.1 ] * coefb;
// Contrainte d'equilibre et bruit associe
cte = [ 5.0 ; 7.0 ; 6.0 ];
cte = diag(cte) * ones(nc,TC(icl));
Moye = [ 0.0 ; 0.0 ; 0.0 ];
Sige = [ 0.1   0.0   0.0 ; ...
         0.0   0.1   0.0 ; ...
         0.0   0.0   0.1 ] * coefb;
// Ensemble des donnees de la classe
classe_o($+1) = list(Mto,Nto,Qto,Rto,mto,nto,qto,dto,Ato,Bto,Cto, ...
                     ctd,Moyd,Sigd,cte,Moye,Sige);

// Stockage des donnees du probleme global
Data_global_o = list(nx,nu,nh,nc,nwd,nwe,nw,nphi,nv, ...
                     xini,MT,mT,dT,classe_o);

