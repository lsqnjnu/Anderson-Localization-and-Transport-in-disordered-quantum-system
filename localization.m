clear
delete(gcp)
parpool('local',48)
a=1;%Ny=50;Nx=50;
tx=1;ty=1;tz=1;m0=2.1;mz=-1.5;
sigma0=eye(2);sigmax=[0,1;1,0];
sigmay=[0,-1i;1i,0];sigmaz=[1,0;0,-1];
Vspx= -1i*tx/(2*a);Vspy= -1i*ty/(2*a);
B=-m0/(2*a^2);Bz=-tz/(2*a^2);

%define the hopping matrix on each lattice
V=sigmaz*(mz-tz-4*B-2*Bz);
Tx=sigmax*Vspx+sigmaz*B;
Ty=sigmay*Vspy+sigmaz*B;
Tz=sigmaz*Bz;

NMAX=1*10^5;%maximum steps
NORTHO=10;%renomalization in every NORTHO steps 
EPS=0.01;%precision
E=0.01;%Fermi energy
%the tunable parameter
%Wn=1.5:0.5:5.5;   %disorder strength
Wn=2:0.5:25;
Nn=[8,10,12,14]; %size of quasi-1d sample
%localization length and covariance
LAMBDAE1=zeros(length(Nn),length(Wn)); %localization length
LAMBDAE2=zeros(length(Nn),length(Wn)); %variance of localiztion length
for nn=1:length(Nn)
Nx=Nn(nn);
Ny=Nx; %height and width to be the same 
%h00 hopping matrix of intra-line in y-direction;
%h01x hopping matrix of inter-line in x-direction;
h00=kron(eye(Ny),V)+kron(diag(ones(1,Ny-1),1),Ty')+kron(diag(ones(1,Ny-1),-1),Ty)+kron(diag(1,-Ny+1),Ty')+kron(diag(1,Ny-1),Ty);
h01x=kron(eye(Ny),Tx);
h01z=kron(eye(Ny),Tz);

H00=kron(eye(Nx),h00)+kron(diag(ones(1,Nx-1),1),h01x)+kron(diag(ones(1,Nx-1),-1),h01x')+kron(diag(1,-Nx+1),h01x)+kron(diag(1,Nx-1),h01x');
H01=kron(eye(Nx),h01z);

wid=Nx*Ny;
%H00 onsite matrix; H01 is the hopping matrix

parfor en=1:length(Wn)
        tic;
        W=Wn(en)
        [lambda,ACC_LAMB] = loca2(E,W,wid,H00,H01,NMAX,EPS,NORTHO );        
        LAMBDAE1(nn,en)=lambda;%localization length 
        LAMBDAE2(nn,en)=ACC_LAMB;%variance of localization length
        
end
save localization LAMBDAE1 LAMBDAE2  Wn Nn 
end

