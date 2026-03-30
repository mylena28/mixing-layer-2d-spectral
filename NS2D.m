%==============================================================
% File: NS2D.m
% Author: Mylena Carvalho Silva
% Date: 2023
%
% Description:
% Main driver for the simulation of a 2D incompressible flow
% (mixing layer / jet) using a pseudo-spectral method.
%
% The solver computes the temporal evolution of the velocity
% field with imposed perturbations, allowing the analysis of
% instability growth and vortex formation.
%
% Governing Equations:
% Incompressible Navier–Stokes equations:
%   du/dt + (u·∇)u = -∇p + ν∇²u
%   ∇·u = 0
%
% Numerical Method:
% - Spatial discretization: Fourier pseudo-spectral method
% - Time integration: Adams–Bashforth (4th order)
% - Pressure treatment: Projection method
%
% Domain:
% - 2D periodic domain
%
% Notes:
% Developed for research in fluid dynamics, instabilities,
% and numerical methods, in the IMERPEC research group.
%==============================================================

clear; clc; close all;

%% ===================== PARAMETERS =====================
ny=64;
nx=128;

Ly=10;
Lx=20;

dx=Lx/(nx);
dy=Ly/(ny);

img=sqrt(-1);

u=1.0;
cfl=0.1;
Re = 10;
r = 0.50;

ni=2*r*u/(Re);

umax = 1.0;
umin = 0.5;

tf= 60.0;

dtd=min(dx^2/ni,dy^2/ni);
dta=min(dx/u,dy/u);
dt=cfl*min(dtd,dta);

nt=round(tf/dt)+1;

%% ===================== GRID =====================
[x,y] = createGrid(nx,ny,Lx,Ly);

%% ===================== WAVENUMBERS =====================
[kx,ky,k2] = createWaveNumbers(nx,ny,Lx,Ly);

%% ===================== INITIAL CONDITION =====================
[u0,v0,p0] = initialCondition(nx,ny,x,y,umax,umin,r);

% Perturbation
[u0,v0] = addPerturbation(u0,v0,ny,nx);

plotar(1, x, y, u0, 'u', "Condicao Inicial u");
plotar2d(2,u0,y,"Condicao Inicial u - 2D", 'u [m/s]','y');

%% ===================== SOLVER =====================
ut0=fft2(u0);
vt0=fft2(v0);

for m=1:nt

    tempo = m*dt;

    % Diffusion
    viscx= ni*k2.*ut0;
    viscy= ni*k2.*vt0;

    % Derivatives
    [dudx,dudy,dvdx,dvdy] = computeDerivatives(ut0,vt0,kx,ky,img);

    % Nonlinear terms
    tnlx = real(u0).*real(dudx) + real(v0).*real(dudy);
    tnly = real(u0).*real(dvdx) + real(v0).*real(dvdy);

    tnlxt = fft2(tnlx);
    tnlyt = fft2(tnly);

    % Projection
    [Ptnlxt,Ptnlyt] = projectionFFT(tnlxt,tnlyt,kx,ky,k2);

    % Time integration (AB4)
    [ut,vt] = timeStepAB4(ut0,vt0,viscx,viscy,Ptnlxt,Ptnlyt,dt);

    % Update
    ut0 = ut;
    vt0 = vt;

    u0 = real(ifft2(ut0));
    v0 = real(ifft2(vt0));

    %% ===== OUTPUT =====
    if mod(m,65)==0

        [p0,w0,cm0] = computeFields(ut0,vt0,tnlxt,tnlyt,kx,ky,k2,img);

        plotar(4, x, y, u0, 'u', sprintf('Campo u, t = %.2f', tempo));
        plotar(5, x, y, v0, 'v', sprintf('Campo v, t = %.2f', tempo));
        plotar(6, x, y, p0, 'p', sprintf('Campo p, t = %.2f', tempo));
        plotar(7, x, y, w0, 'w', sprintf('Campo w, t = %.2f', tempo));
        plotar2(8, x, y, cm0, 'div(u)', sprintf('Conservacao de Massa, t = %.2f', tempo));

    end

end

%% ===================== FUNCTIONS =====================

function [x,y] = createGrid(nx,ny,Lx,Ly)
    x = (1:nx)*Lx/nx;
    y = (Ly/2) - (1:ny)*Ly/ny;
end

function [kx,ky,k2] = createWaveNumbers(nx,ny,Lx,Ly)

    kx = zeros(1,nx);
    ky = zeros(1,ny);

    for i=1:nx/2+1
        kx(i)=2*pi/Lx*(i-1);
    end
    for i=nx/2+2:nx
        kx(i)=2*pi/Lx*(i-1-nx);
    end

    for j=1:ny/2+1
        ky(j)=2*pi/Ly*(j-1);
    end
    for j=ny/2+2:ny
        ky(j)=2*pi/Ly*(j-1-ny);
    end

    k2=zeros(ny,nx);
    for i=1:nx
        for j=1:ny
            k2(j,i)=kx(i)^2 + ky(j)^2 + eps/2;
        end
    end
end

function [u0,v0,p0] = initialCondition(nx,ny,x,y,umax,umin,r)

    u0=zeros(ny,nx);
    v0=zeros(ny,nx);
    p0=zeros(ny,nx);

    for i=1:nx
        for j=1:ny
            %Camada de mistura em desenvolvimento Temporal
            u0(j,i) = (umax+umin)/2 + (umax-umin)/2 * tanh((20/4)*((abs(y(j))+1e-8)/r - r/(abs(y(j))+1e-8)));
            %Jato temporal
            %u0(j,i) = (umax+umin)/2-((umax-umin)/2)*tanh((20/4)*((abs(y(j))/r)-(r/abs(y(j)))));
        end
    end
end

function [u0,v0] = addPerturbation(u0,v0,ny,nx)
    u0 = u0 + (rand(ny,nx)-0.5)*0.05;
    v0 = v0 + (rand(ny,nx)-0.5)*0.05;
end

function [dudx,dudy,dvdx,dvdy] = computeDerivatives(ut0,vt0,kx,ky,img)

    [ny,nx] = size(ut0);

    for i=1:nx
        for j=1:ny
            dudxt(j,i)=img*kx(i)*ut0(j,i);
            dudyt(j,i)=img*ky(j)*ut0(j,i);
            dvdxt(j,i)=img*kx(i)*vt0(j,i);
            dvdyt(j,i)=img*ky(j)*vt0(j,i);
        end
    end

    dudx=ifft2(dudxt);
    dudy=ifft2(dudyt);
    dvdx=ifft2(dvdxt);
    dvdy=ifft2(dvdyt);
end

function [Ptnlxt,Ptnlyt] = projectionFFT(tnlxt,tnlyt,kx,ky,k2)

    [ny,nx] = size(tnlxt);

    for i=1:nx
        for j=1:ny
            tmp=(tnlxt(j,i)*kx(i)+tnlyt(j,i)*ky(j))/k2(j,i);
            Ptnlxt(j,i)=tnlxt(j,i)-tmp*kx(i);
            Ptnlyt(j,i)=tnlyt(j,i)-tmp*ky(j);
        end
    end
end

function [ut,vt] = timeStepAB4(ut0,vt0,viscx,viscy,Ptnlxt,Ptnlyt,dt)

    Ax1 = viscx + Ptnlxt;
    Ax2 = viscx + Ptnlxt + dt*Ax1;
    Ax3 = viscx + Ptnlxt + dt*Ax2;
    Ax4 = viscx + Ptnlxt + dt*Ax3;

    ut = ut0 - (55*Ax4 - 59*Ax3 + 37*Ax2 - 9*Ax1)*(dt/24);

    Ay1 = viscy + Ptnlyt;
    Ay2 = viscy + Ptnlyt + dt*Ay1;
    Ay3 = viscy + Ptnlyt + dt*Ay2;
    Ay4 = viscy + Ptnlyt + dt*Ay3;

    vt = vt0 - (55*Ay4 - 59*Ay3 + 37*Ay2 - 9*Ay1)*(dt/24);
end

function [p0,w0,cm0] = computeFields(ut0,vt0,tnlxt,tnlyt,kx,ky,k2,img)

    [ny,nx] = size(ut0);

    for i=1:nx
        for j=1:ny
            pt0(j,i)=img/k2(j,i)*(tnlxt(j,i)*kx(i)+tnlyt(j,i)*ky(j));
            wt0(j,i)=img*kx(i)*vt0(j,i)-img*ky(j)*ut0(j,i);
            cmt0(j,i)=img*kx(i)*ut0(j,i)+img*ky(j)*vt0(j,i);
        end
    end

    p0 = real(ifft2(pt0));
    w0 = real(ifft2(wt0));
    cm0 = real(ifft2(cmt0));
end

%% ===================== PLOTS =====================

function plotar(n,x,y,u,tituloa, titulo)
  figure(n);
  imagesc(x,y,u);
  set(gca, 'YDir', 'normal');
  xlabel("x [m]");
  ylabel("y [m]");
  cb = colorbar;
  title(cb, tituloa);
  title(titulo);
  xlim([0, 20]);
  ylim([-5, 5]);
  axis('equal')
  grid off;
  print("-dpng", sprintf('%s.png', titulo));
end

function plotar2(n,x,y,u,tituloa, titulo)
  figure(n);
  surf(x,y,u);
  xlabel("x [m]");
  ylabel("y  [m]");
  cb = colorbar;
  title(cb, tituloa);
  title(titulo);
  print("-dpng", sprintf('%s.png', titulo));
end

function plotar2d(n,x,y,titulo, titulox, tituloy)
  figure(n);
  plot(x,y,'LineWidth',2);
  xlabel(titulox);
  ylabel(tituloy);
  title(titulo);
  print("-dpng", sprintf('%s.png', titulo));
end
