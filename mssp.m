function [Z, W] = mssp(x, P, alpha, beta, kappa)
%MSSP Merwe Scaled Z Points
%   [Z, W] = MSSP() returns the Van der Merwe scaled Z points Z 
%   and weights W for zero mean, identity covariance, spread alpha=1e-3, 
%   prior knowledge beta=2, secondary scaling kappa=0. 
%
%   [Z, W] = MSSP(X) returns the Van der Merwe scaled Z points 
%   Z and weights W for mean X, identity covariance, spread alpha=1e-3, 
%   prior knowledge beta=2, and secondary scaling kappa=0. X is a D-by-1 
%   vector.
%
%   [Z, W] = MSSP(X,P) returns the Van der Merwe scaled Z 
%   points Z and weights W for mean X, covariance P, spread alpha=1e-3, 
%   prior knowledge beta=2, and secondary scaling kappa=0. P is a
%   D-by-D matrix. 
%
%   [Z, W] = MSSP(X,P,ALPHA) returns the Van der Merwe scaled 
%   Z points Z and weights W for mean X, covariance P, spread
%   ALPHA, prior knowledge beta=2, secondary scaling kappa=0.
%
%   [Z, W] = MSSP(X,P,ALPHA,BETA) returns the Van der Merwe scaled 
%   Z points Z and weights W for mean X, covariance P, spread
%   ALPHA, prior knowledge BETA, secondary scaling kappa=0.
%
%   [Z, W] = MSSP(X,P,ALPHA,BETA,KAPPA) returns the Van der Merwe 
%   scaled Z points Z and weights W for mean X, covariance P, 
%   spread ALPHA, prior knowledge BETA, secondary scaling KAPPA.
%
%   Z is an N-by-D matrix and W is a N-by-2 matrix where W(:,1) 
%   are the mean weights and W(:,2) are the covariance weights.
%
%   Example:
%
%     x = [-1; 0.5]; P = [2.5 5; 5 11]; 
%     figure; hold on; legend; 
%     npts=100; 
%     tt = linspace(0, 2*pi, npts);
%     x1 = cos(tt); x2=sin(tt);
%     ap = [x1(:) x2(:)]';
%     for i = 1:3
%         [v,d]=eig(P); 
%         d = i * sqrt(d); 
%         bp = (v*d*ap) + repmat(x, 1, size(ap,2)); 
%         plot(bp(1,:), bp(2,:), "k-", 'LineWidth',2, "HandleVisibility", "off");  % [1,2,3] std. dev. ellipse
%     end
%     [Z, W] = mssp(x, P, 0.8, 2, 0); % Z points
%     scatter(Z(:,1), Z(:,2), 100, "k", "filled", "Marker", "d", "DisplayName", "Merwe Scaled Z Points");
%
%   References:
%      R. Van der Merwe "P-Point Kalman Filters for Probabilitic 
%      Inference in Dynamic State-Space Models" (Doctoral dissertation)
%
% Copyright 2025 by Benjamin L. Hanson, published under BSD 2-Clause License.

if nargin < 1
    x     = 0; 
    P     = 1; 
    alpha = 1e-3;
    beta  = 2;
    kappa = 0;
    n     = 3; 
else
    [d, ~] = size(x); 
end

if nargin<2
    P     = eye(d); 
    alpha = 1e-3;
    beta  = 2;
    kappa = 0;
    n     = 2*d+1; 
elseif nargin<3
    [d1_P, d2_P] = size(P);
    if (d1_P ~= d)||(d2_P ~= d)
        error("BadPDimension");
    end
    alpha = 1e-3;
    beta  = 2;
    kappa = 0;
    n     = 2*d+1; 
elseif nargin<4
    [d1_P, d2_P] = size(P);
    if (d1_P ~= d)||(d2_P ~= d)
        error("BadPDimension");
    end
    if ~isscalar(alpha)
        error("BadAlphaDimension");
    else
        if (alpha < 0)||(alpha > 1)
            error("BadAlpha");
        end
    end
    beta  = 2;
    kappa = 0;
    n     = 2*d+1; 
elseif nargin<5
    [d1_P, d2_P] = size(P);
    if (d1_P ~= d)||(d2_P ~= d)
        error("BadPDimension");
    end
    if ~isscalar(alpha)
        error("BadAlphaDimension");
    else
        if (alpha < 0)||(alpha > 1)
            error("BadAlpha");
        end
    end
    if ~isscalar(beta)
        error("BadBetaDimension");
    else
        if (beta < 0)
            error("BadBeta");
        end
    end
    kappa = 0;
    n     = 2*d+1; 
elseif nargin<6
    [d1_P, d2_P] = size(P);
    if (d1_P ~= d)||(d2_P ~= d)
        error("BadPDimension");
    end
    if ~isscalar(alpha)
        error("BadAlphaDimension");
    else
        if (alpha < 0)||(alpha > 1)
            error("BadAlpha");
        end
    end
    if ~isscalar(beta)
        error("BadBetaDimension");
    else
        if (beta < 0)
            error("BadBeta");
        end
    end
    if ~isscalar(kappa)
        error("BadKappaDimension");
    else
        if (kappa < 0)
            error("BadKappa");
        end
    end
    n     = 2*d+1; 
else
    error("BadNumberOfInputs");
end

lambda = alpha^2 * (d + kappa) - d; 
c = .5 / (d + lambda); 
W = c .* ones(n, 2);
W(1,1) = lambda / (d + lambda); 
W(1,2) = lambda / (d + lambda) + (1 - alpha^2 + beta); 

L = chol((lambda + d) .* P);
Z = NaN(n,d);
Z(1,:) = x';
for i = 1:d
    Z(i+1,:)   = x' + L(i,:); 
    Z(d+i+1,:) = x' - L(i,:); 
end

end