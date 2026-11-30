function varargout = palm_cacic(varargin)
% Correlation Analysis of Canonical and Independent Components (CACIC).
%
%   [...] = palm_cacic(Y,X,Z,W,NpcaY,NpcaX,nP,method,nrm,nK,Sel,Uref,Vref)
%
% Inputs (varargin, positional):
%   Y, X, Z, W   = input variables / nuisance
%   NpcaY, NpcaX = Number of PCA components to retain.
%                  Integers >= 1 are the number of PCs.
%                  Values strictly between 0 and 1 are the fraction
%                  of variance explained (note that 1 means one PC,
%                  not 100% of the variance).
%                  If 0 is supplied, the number is determined
%                  automatically using the Wachter method.
%                  If nothing [] is supplied, all are retained.
%                  Default: []
%   nP           = Number of permutations or permutation set.
%                  A permutation set is a matrix with one permutation
%                  per column, with N' rows (the number of columns of
%                  Qz, i.e., N minus the rank of Z; with Theil, the
%                  number of rows kept by SelY). Only Y is permuted.
%                  The first column is ignored: the first permutation
%                  is always the identity.
%                  Default: 1
%   method       = Use 'cca' for CCA, or 'stack' or 'sum'
%                  for CCA+ICA ('cca+ica', 'ccaica' and 'ica' are
%                  the same as 'stack'). Default: 'cca'
%   nrm          = Normalize variables Y and X to unit variance
%                  before doing PCA? Default: false
%   nK           = FWE-correct the p-vals for the loadings up to
%                  the nK-th component. If not supplied or 0, does
%                  not correct (i.e., p-vals for loadings are uncorrected).
%                  Default: 0
%   Sel          = Use [] for HJ, or a selection matrix for Theil.
%                  Use -1 for Theil with automatic selection.
%                  To use different settings for each side, pass a
%                  cell array {SelY,SelX}: SelY applies to Y (with Z)
%                  and SelX to X (with W). A single array, or a cell
%                  array with one element, applies to both sides.
%                  Default: []
%   Uref, Vref   = Optional ICA reference signals, N by nRef each, to be
%                  given together. They guide the ICA (no effect on the
%                  components with 'cca', other than their signs). After
%                  each component is extracted, the reference that guided
%                  it (if any) is retired, as it has found its pair, and
%                  the component is regressed out of the references still
%                  active. A reference also retires if it becomes fully
%                  explained by the components already found, or if more
%                  references remain than components left to extract
%                  (then those most like the component just found).
%                  Outputs are sorted by canonical correlation,
%                  not by reference order. NpcaY and NpcaX are raised
%                  (with a warning) if they would keep fewer components
%                  than there are references. Default: []
%
% Outputs (varargout, in this order):
%   pvals        = FWER-corrected pvals using closure.
%   cc1          = Canonical correlations post ICA (unpermuted).
%   Aq, Bq, Uq, Vq = Canonical coefficients and variables in the original
%                  spaces (i.e., N by Ny and N by Nx).
%   pA, pB       = p-values for the loadings.
%   Qz, Qw       = Semi-orthogonal residualisation matrices.
%   extrasY, extrasX = Extra PCA/GLM information (includes Aqp/Bqp).
%
% _____________________________________
% Anderson M. Winkler
% National Institutes of Health
% Jun/2022
% http://brainder.org

% Parse inputs
narginchk(4,13);
Y = varargin{1};
X = varargin{2};
Z = varargin{3};
W = varargin{4};
opt = {[], [], 1, 'cca', false, 0, [], [], []}; % NpcaY..Vref defaults
for i = 1:(nargin-4)
    opt{i} = varargin{i+4};
end
[NpcaY,NpcaX,nP,method,nrm,nK,Sel,Uref,Vref] = opt{:};
method = lower(method);
if ~any(strcmp(method,{'cca','sum','stack','ica','cca+ica','ccaica'}))
    error('Unknown method: ''%s''. Use ''cca'', ''stack'' or ''sum''.',method);
end
if iscell(Sel)
    switch numel(Sel)
        case 0
            SelY = []; SelX = [];
        case 1
            SelY = Sel{1}; SelX = Sel{1};
        case 2
            SelY = Sel{1}; SelX = Sel{2};
        otherwise
            error('Sel must be an array, or a cell array with 1 or 2 elements (Y side, X side).');
    end
else
    SelY = Sel; SelX = Sel;
end
isbadnpca = @(n) ~isempty(n) && (~isscalar(n) || ~isreal(n) || ~isfinite(n) || n < 0 || (n >= 1 && n ~= round(n)));
if isbadnpca(NpcaY) || isbadnpca(NpcaX)
    error('NpcaY and NpcaX must each be [], 0, a fraction between 0 and 1, or a positive integer.');
end
if ischar(nK) || isstring(nK)
    if ~strcmpi(nK,'auto')
        error('nK must be ''auto'' or a non-negative integer.');
    end
    nK = 'auto';
elseif ~isscalar(nK) || ~isreal(nK) || nK < 0 || nK ~= round(nK)
    error('nK must be ''auto'' or a non-negative integer.');
end
if xor(isempty(Uref),isempty(Vref))
    error('Uref and Vref must be given together, or both left empty.');
end
if ~isempty(Uref) && (size(Uref,1) ~= size(Y,1) || size(Vref,1) ~= size(X,1) || size(Uref,2) ~= size(Vref,2))
    error('Uref and Vref must be N by nRef, with the same nRef for both.');
end
isconst = @(R) all(bsxfun(@eq,R,R(1,:)),1);
if ~isempty(Uref) && (any(isconst(Uref)) || any(isconst(Vref)))
    error('References must not be constant: Uref columns %s, Vref columns %s are.', ...
        mat2str(find(isconst(Uref))),mat2str(find(isconst(Vref))));
end

% Add RobustICA to the path (for standalone, otherwise already in
% palm_checkprogs.m)
[mpth,~,~] = fileparts(mfilename('fullpath'));
addpath(fullfile(mpth,'lib','robustica'));

% Mean-center nuisance variables, remove (eventual) intercept,
% then add one.
% If the intercept is present through a linear combination of
% multiple columns, no problem as after mean-centering, at least
% one eigenvalue will be zero, and thus that dimension will
% be removed when PCA is done below.
% This should only be done if the Theil method is not used, otherwise
% we mess up with the rank of the part of Z that is removed
%if isempty(SelY) && isempty(SelX)
%    Z = horzcat(center(Z),ones(size(Z,1),1));
%    W = horzcat(center(W),ones(size(W,1),1));
%end

% Dimensionality reduction (note can't have more refs than dims in ICA with reference)
nRef = size(Uref,2);
[Yqp,LY,extrasY] = pcaside(Y,Z,NpcaY,nrm,SelY,nRef,'Y','NpcaY'); % Qz'*Y*pinv(extrasY.glm_std_res) = Yqp*LY'
Qz = extrasY.semi_ortho;
[Xqp,LX,extrasX] = pcaside(X,W,NpcaX,nrm,SelX,nRef,'X','NpcaX'); % Qw'*X*pinv(extrasX.glm_std_res) = Xqp*LX'
Qw = extrasX.semi_ortho;

% These Nnew are same as N' = N-rank(Z) if Z is full rank,
% and are used to scale CCA outputs to have unit variance.
NnewY  = size(Qz,2);
NnewX  = size(Qw,2);

% If nP is a matrix, use it as set of permutation indices
if numel(nP) > 1
    Pset = nP;
    nP = size(Pset,2);
else
    Pset = [];
end
if ~isempty(Pset)
    if size(Pset,1) ~= NnewY
        error(['The permutation set must have %d rows (N'', the number of ' ...
            'columns of Qz), but it has %d.'],NnewY,size(Pset,1));
    end
    if ~all(all(bsxfun(@eq,sort(Pset,1),(1:NnewY)')))
        error('Each column of the permutation set must be a permutation of 1:%d.',NnewY);
    end
end

% Number of CCs. Permuting rows doesn't change rank, so this is the
% same for every permutation. References don't limit K: they only
% guide the ICA, and outputs are sorted by strength of correlation.
K = min(rank(Qz*Yqp),rank(Qw*Xqp));
if ~ischar(nK) && nK > K
    warning('nK = %d is larger than the number of canonical components (%d); using %d.',nK,K,K);
    nK = K;
end
if nRef > K
    error(['%d references were given, but the data support only %d canonical ' ...
        'components (after residualisation and PCA). Supply fewer references.'],nRef,K);
end

% Residualised data, used for the loadings. Computed as Qz*(Qz'*Y),
% not Qz*Qz'*Y, which would form an N by N matrix.
QzQzY = Qz*(Qz'*Y);
QwQwX = Qw*(Qw'*X);

% For each permutation
tic
for p = 1:nP
    fprintf('Permutation %d/%d: ',p,nP);
    if p == 1
        % First permutation is no permutation
        idxY = (1:NnewY);
        idxX = (1:NnewX);
    else
        % If not first permutation, permute randomly
        if numel(Pset)
            % If Pset is provided, we use it to shuffle
            idxY = Pset(:,p);
            idxX = (1:NnewX);
        else
            % Otherwise we shuffle randomly
            idxY = randperm(NnewY);
            idxX = randperm(NnewX);
        end
    end

    % This is the "sequential" way
    % For each canonical component, do the CCA from k onwards
    % This will not affect the first permutation, but will effectively
    % remove from later k the earlier ones. Since these later ones will
    % only be tested if the earlier ones were significant (step-down)
    % this means the earlier ones will act as nuisance, and will not be
    % permuted together.
    % The ICA draws random numbers; restore the state afterwards so
    % that these draws don't change which permutations come next
    % (the same seed then gives the same permutations with any method).
    rngstate = rng;
    [ccs,Aqps,Bqps,Us,Vs] = intraperm(Qz*Yqp(idxY,:),Qw*Xqp(idxX,:),NnewY,NnewX,method,K,Uref,Vref);
    rng(rngstate);
    Ts = wilks(ccs); % test statistic

    % Loadings
    Lload = abs(bcorr(QzQzY,Us));
    Rload = abs(bcorr(QwQwX,Vs));

    % Keep the results of the 1st permutation
    if p == 1
        cc1    = ccs;
        T1     = Ts;
        extrasY.Aqp = Aqps;
        extrasX.Bqp = Bqps;
        Lload1 = Lload;
        Rload1 = Rload;
        pvals  = zeros(size(ccs));
        Lcnt   = zeros(size(Lload));
        Rcnt   = zeros(size(Rload));
    end

    % Increment counter for the p-value
    pvals = pvals + (T1 <= Ts);

    % Increment counters for the p-values of the loadings
    if strcmpi(nK,'auto')
        for k = 1:numel(ccs)
            idx = 1:k;
            Lcnt(:,k) = Lcnt(:,k) + (max(max(Lload(:,idx),[],1),[],2) >= Lload1(:,k));
            Rcnt(:,k) = Rcnt(:,k) + (max(max(Rload(:,idx),[],1),[],2) >= Rload1(:,k));
        end
    elseif nK
        idx = 1:nK;
        Lcnt = Lcnt + (max(max(Lload(:,idx),[],1),[],2) >= Lload1);
        Rcnt = Rcnt + (max(max(Rload(:,idx),[],1),[],2) >= Rload1);
    else
        Lcnt = Lcnt + (Lload >= Lload1);
        Rcnt = Rcnt + (Rload >= Rload1);
    end
end
if nP > 1
    fprintf('Time per permutation: %g\n', toc/nP);
end

% Compute the p-values
pvals = cummax(pvals/nP,2);
pA    = Lcnt/nP;
pB    = Rcnt/nP;
if ~ischar(nK) && nK
    pA(:,nK+1:end) = NaN;
    pB(:,nK+1:end) = NaN;
end

% Canonical variables from residualised data after PCA:
%Uqp = Qz*Yqp*Aqp;
%Vqp = Qw*Xqp*Bqp;

% Canonical coefficients/variables that refer to residualised data before PCA:
Aq = pinv(LY')*extrasY.Aqp;
Bq = pinv(LX')*extrasX.Bqp;
Uq = bsxfun(@rdivide,QzQzY,extrasY.glm_std_res)*Aq;
Vq = bsxfun(@rdivide,QwQwX,extrasX.glm_std_res)*Bq;

% Pack outputs
out = {pvals,cc1,Aq,Bq,Uq,Vq,pA,pB,Qz,Qw,extrasY,extrasX};
varargout = out(1:nargout);
end

% =================================================================
function [Yqp,LY,extras] = pcaside(Y,Z,Npca,nrm,Sel,nRef,side,argname)
% Residualise one side against its nuisance and reduce it with PCA,
% keeping the number of components requested by Npca ([] for all,
% 0 for Wachter, a fraction for variance explained, or an integer),
% but never fewer than nRef, the number of references.
if Npca == 0
    [Yqp,LY,~,extras] = palm_pca(Y,0,Z,nrm,Sel);
    nComp = size(Yqp,2);
    if nComp >= nRef
        return
    end
    % Too few: redo with all components, so more can be kept below
    [Yqp,LY,~,extras] = palm_pca(Y,rank(Y),Z,nrm,Sel);
else
    [Yqp,LY,~,extras] = palm_pca(Y,rank(Y),Z,nrm,Sel);
    if isempty(Npca)
        nComp = size(Yqp,2);
    elseif Npca >= 1
        nComp = min(Npca,size(Yqp,2)); % residualisation may leave fewer than rank(Y)
    else % fraction of variance explained
        nComp = find(cumsum(extras.variance_explained') >= Npca,1);
    end
end
if nComp < nRef
    if size(Yqp,2) < nRef
        error(['%d references were given, but after residualisation %s has ' ...
            'only %d dimensions. Supply fewer references.'],nRef,side,size(Yqp,2));
    end
    warning(['%s kept %d PCA components, fewer than the %d references; ' ...
        'keeping %d instead, so that every reference can have a pair.'],argname,nComp,nRef,nRef);
    nComp = nRef;
end
Yqp = Yqp(:,1:nComp);
LY  = LY (:,1:nComp);
end

% =================================================================
function [cc,A,B,U,V] = cca(Y,X,dfY,dfX)
% The usual CCA, more concise than palm_cca.m without arg checking
% and without test statistics
[Qy,Ry,Ty] = qr(Y,0);
[Qx,Rx,Tx] = qr(X,0);
K  = min(rank(Y),rank(X));
[L,D,M] = svd(Qy'*Qx,'econ');
cc = min(max(diag(D(1:K,1:K))',0),1);
A  = Ry\L(:,1:K)*sqrt(dfY);
B  = Rx\M(:,1:K)*sqrt(dfX);
A(Ty,:) = A;
B(Tx,:) = B;
U       = Y*A;
V       = X*B;
end

% =================================================================
function [cc,A,B,U,V,refidx] = ccaica(Y,X,dfY,dfX,method,Uref,Vref)
% Given two sets of variables, run an initial CCA, producing left
% and right canonical variables; these are combined using one of two
% methods: 'stack' or 'sum'. Then do an ICA, and combine the canonical
% loadings with the unmixing coefficients. Return unmixing coefficients
% (A and B) that act on the initial inputs, the separated
% sources (U and V), and the diagonal of their correlation (cc).
% Sources and coefficients are sorted such that corr(U,V) has a
% dominant diagonal. refidx says, for each output column, which
% reference (column of Uref/Vref) constrained that source, or 0 if
% the source was unconstrained.
[~,Amix,Bmix,Umix,Vmix] = cca(Y,X,dfY,dfX);
switch method
    case 'sum'
        UVmix = Umix+Vmix;
        UVref = Uref+Vref;
    case {'stack','ica','cca+ica','ccaica'}
        UVmix = vertcat(Umix,Vmix);
        UVref = vertcat(Uref,Vref);
end
srcref = zeros(1,size(UVmix,2)); % reference behind each source (0 = none)
if isempty(Uref) && isempty(Vref)
    [~,mixUV,~,~] = robustica(UVmix',{'prewhi',false});
else
    % palm_icaref returns the referenced sources first, in reference order
    [~,mixUV,~] = palm_icaref(UVmix',UVref','nIC',size(UVmix,2),'nPCA','full');
    srcref(1:size(Uref,2)) = 1:size(Uref,2);
end
unmixUV = inv(mixUV');
A = Amix*unmixUV*sqrt((dfY-1)/dfY); %#ok<MINV>
B = Bmix*unmixUV*sqrt((dfX-1)/dfX); %#ok<MINV>
U = Y*A;
V = X*B;
[cc,idxU,idxV,signflip] = todiag(bcorr(U,V));
cc = diag(cc)';
A = A(:,idxU)*signflip;
B = B(:,idxV);
U = U(:,idxU)*signflip;
V = V(:,idxV);
refidx = srcref(idxU);
end

% =================================================================
function [cc,A,B,U,V] = intraperm(Y,X,dfY,dfX,method,K,Uref,Vref)
% This is the main function, that calls ccaica, cumulatively do the
% products for the coefficients such that they can be applied to the
% original data to produce canonical post-ICA variables, diagonalises
% via permutation of rows and columns the correlation matrix, sort
% them in descending order, and flips signs to make sure all
% correlations are positive.
Yk = Y;
Xk = X;
% References guide ICA; with CCA they are only align signs
useref = ~isempty(Uref) && ~strcmp(method,'cca');
if useref
    % Project the reference to the space spanned by the data such that the
    % effective reference contains only variance already in the data
    Urefeff = Y*(Y\Uref);
    Vrefeff = X*(X\Vref);
else
    Urefeff = zeros(size(Y,1),0);
    Vrefeff = zeros(size(X,1),0);
end
active = 1:size(Urefeff,2); % references still looking for their pair
Urefk  = Urefeff;
Vrefk  = Vrefeff;
Urem   = zeros(size(Y,1),0); % canonical variables extracted so far
Vrem   = zeros(size(X,1),0);
for k = 1:K
    fprintf('%d ',k)
    if strcmp(method,'cca')
        [~,Ak,Bk] = cca(Yk,Xk,dfY,dfX);
        refk = 0;
    else
        [~,Ak,Bk,~,~,refidx] = ccaica(Yk,Xk,dfY,dfX,method,Urefk,Vrefk);
        refk = refidx(1); % reference (among the active ones) behind the kept pair, or 0
    end
    uk   = Yk*Ak(:,1); % the pair kept at this step, before deflating
    vk   = Xk*Bk(:,1);
    Urem = [Urem uk]; %#ok<AGROW>
    Vrem = [Vrem vk]; %#ok<AGROW>
    A = [Ak null(Ak')];
    B = [Bk null(Bk')];
    if k == 1
        Aks = A;
        Bks = B;
    else
        Aks(:,k:end) = Aks(:,k:end)*A;
        Bks(:,k:end) = Bks(:,k:end)*B;
    end
    Yk = Yk*A(:,2:end);
    Xk = Xk*B(:,2:end);
    if useref && ~isempty(active)
        % Retire the reference whose pair was found
        retire = [];
        if refk > 0
            retire = refk;
        end
        % palm_icaref can't constrain more sources than remain. If more
        % references are active than pairs left (because unreferenced
        % pairs were kept earlier), also retire those that the kept
        % pair resembles most.
        nleft  = min(size(Yk,2),size(Xk,2));
        nextra = numel(active) - numel(retire) - nleft;
        if nextra > 0
            cand = setdiff(1:numel(active),retire);
            m    = abs(bcorr(Urefk(:,cand),uk)) + abs(bcorr(Vrefk(:,cand),vk));
            m(~isfinite(m)) = 0;
            [~,o]  = sort(m,'descend');
            retire = [retire cand(o(1:nextra))]; %#ok<AGROW>
        end
        active(retire) = [];
        % Regress what has been extracted so far out of the references
        % that are still active
        Urefk = Urefeff(:,active) - Urem*(Urem\Urefeff(:,active));
        Vrefk = Vrefeff(:,active) - Vrem*(Vrem\Vrefeff(:,active));
        % A reference that is now (numerically) explained by the
        % pairs already found has found its pair too: retire it
        done = sum(Urefk.^2,1) <= 1e-12*sum(Urefeff(:,active).^2,1) | ...
               sum(Vrefk.^2,1) <= 1e-12*sum(Vrefeff(:,active).^2,1);
        active(done)   = [];
        Urefk(:,done)  = [];
        Vrefk(:,done)  = [];
    end
end
fprintf('\n');
Uks = Y*Aks;
Vks = X*Bks;
[cc,idxU,idxV,signflip] = todiag(bcorr(Uks,Vks));
if isvector(cc)
    cc = cc(1);
else
    cc = diag(cc)';
end
cc = cc(1:min(K,numel(cc))); % only the K components actually estimated
A = Aks(:,idxU(1:K))*signflip(1:K,1:K);
B = Bks(:,idxV(1:K));
U = Uks(:,idxU(1:K))*signflip(1:K,1:K);
V = Vks(:,idxV(1:K));
if ~isempty(Uref)
    % Align signs with the original references: match each component
    % to its best reference
    jcorr = abs(bcorr(Uref,U)) + abs(bcorr(Vref,V));
    jcorr(~isfinite(jcorr)) = 0; % e.g., constant references
    [~,idxR,idxC] = todiag(jcorr);
    s = ones(1,K);
    for n = 1:min(size(Uref,2),K)
        r = idxR(n);
        c = idxC(n);
        s(c) = sign(bcorr(Uref(:,r),U(:,c)) + bcorr(Vref(:,r),V(:,c)));
    end
    s(s == 0 | ~isfinite(s)) = 1;
    S = diag(s);
    A = A*S;
    B = B*S;
    U = U*S;
    V = V*S;
end
end

% =================================================================
function [Y,idxR,idxC,S] = todiag(X)
% Takes a matrix X and ensures it has a dominant diagonal based
% on largest values. The reordering of rows and columns is determined
% by the returned indices idxR and idxC: Y = X(idxR,idxC). Return also
% a sign-flipping matrix that can be used to swap signs of the original
% variables used to create X if X is a correlation or covariance matrix.
Sx      = sign(X); % sign is preserved for later
X       = abs(X);  % ordering is based on absolute values
Y       = X;       % Y is modified below
[nR,nC] = size(X);
N       = min(nR,nC);
idxR    = zeros(1,N);
idxC    = zeros(1,N);
mi      = min(Y(:))-1;
for n = 1:N
    ma      = max(Y(:));
    [r,c]   = find(Y == ma,1);
    idxR(n) = r;
    idxC(n) = c;
    Y(r,:)  = mi;
    Y(:,c)  = mi;
end
idxR  = [idxR setdiff(1:nR,idxR)];
idxC  = [idxC setdiff(1:nC,idxC)];
Y     = X(idxR,idxC).*Sx(idxR,idxC);
if isvector(Y)
    S = sign(Y(1));
else
    S = diag(sign(diag(Y)));
end
end

% =================================================================
function C = bcorr(X,Y)
% Basic equivalent to "corr" that works in Octave and in Matlab
% versions that don't have broadcasting.
X = bsxfun(@minus,  X,mean(X,1));
Y = bsxfun(@minus,  Y,mean(Y,1));
X = bsxfun(@rdivide,X,std(X,1));
Y = bsxfun(@rdivide,Y,std(Y,1));
C = (X'*Y)/size(X,1);
end

% % =================================================================
% function X = center(X)
% % Mean center a matrix and remove constant columns.
% icte = sum(diff(X,1,1).^2,1) == 0;
% X = bsxfun(@minus,X,mean(X,1));
% X(:,icte) = [];
% end

% =================================================================
function lW = wilks(cc)
% Compute Wilks' lambda test statistic.
cc = min(abs(cc),1-eps); % avoid log(0) if a correlation is exactly 1
lW = -fliplr(cumsum(fliplr(log(1-cc.^2))));
end

% % =================================================================
% function R = roy(cc) % NOT IN USE
% % Compute Roy's test statistic.
% R = cc.^2;
% end
%
% % =================================================================
% function T = pillai(cc) % NOT IN USE
% % Compute Pillai's trace statistic.
% T = fliplr(cumsum(fliplr(cc)));
% end
%
% % =================================================================
% function [cc,A,B,U,V] = icapair(Umix,Vmix,df,method) % NOT IN USE.
% % Given two sets of prewhitened variables (such as after CCA),
% % combine them using one of two methods: 'stack' or 'sum'.
% % do an ICA, and return unmixing coefficients (A and B), separated
% % sources (U and V), and the diagonal of their correlation (cc).
% % Sources and coefficients are sorted such thay corr(U,V) has a
% % dominant diagonal.
% % The main difference between this and "ccaica" is that this one
% % assumes inputs are not subjected to CCA again everytime (i.e. for
% % every k). Probably a bad idea, and not currently in use.
% switch method
%     case 'sum'
%         UVmix = Umix+Vmix;
%     case 'stack'
%         UVmix = vertcat(Umix,Vmix);
% end
% [~,mixUV,~,~] = robustica(UVmix',{'prewhi',false});
% unmixUV = inv(mixUV')*sqrt(df/(df+1)); %#ok<MINV>
% U  = Y*unmixUV;
% V  = X*unmixUV;
% [cc,idxU,idxV,signflip] = todiag(bcorr(U,V));
% cc = diag(cc)';
% A  = unmixUV(:,idxU)*signflip;
% B  = unmixUV(:,idxV);
% U  = U(:,idxU)*signflip;
% V  = V(:,idxV);
% end
%
% % =================================================================
% function [cc,A,B,U,V] = ccaica2(Y,X,dfY,dfX,method)
% % Given two sets of variables, run an initial CCA, producing left
% % and right canonical variables; these are summed, then the loadings
% % are computed versus the original variables. The result is subjected
% % to ICA. The unmixing coefficients are used
% [~,Amix,Bmix,Umix,Vmix] = cca(Y,X,dfY,dfX);
% UVmix = Umix+Vmix;
% L = atanh(corr(UVmix,[Y,X]));
% [~,mixUV,~,~] = robustica(L,{'prewhi',false});
% unmixUV = inv(mixUV');
% A = Amix*unmixUV*sqrt((dfY-1)/dfY); %#ok<MINV>
% B = Bmix*unmixUV*sqrt((dfX-1)/dfX); %#ok<MINV>
% U = Y*A;
% V = X*B;
% [cc,idxU,idxV,signflip] = todiag(bcorr(U,V));
% cc = diag(cc)';
% A = A(:,idxU)*signflip;
% B = B(:,idxV);
% U = U(:,idxU)*signflip;
% V = V(:,idxV);
% end
