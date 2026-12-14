function result = palm_cacic(Y,X,Z,W,varargin)
% Correlation Analysis of Canonical and Independent Components (CACIC).
%
%   result = palm_cacic(Y,X,Z,W)
%   result = palm_cacic(Y,X,Z,W,'name',value,...)
%   result = palm_cacic(Y,X,Z,W,opts)
%   result = palm_cacic(Y,X,Z,W,opts,'name',value,...)
%
% Y and X are the two sets of variables (N by Ny and N by Nx), of interest,
% whereas Z and W are their nuisance variables (N by Nz and N by Nw).
% The other settings are optional, given as name-value pairs, or as fields
% of a struct (opts), or both (the pairs then override the struct). Names are
% case-insensitive. In recent MATLAB versions, name=value syntax also works:
% palm_cacic(Y,X,Z,W,method='stack',numPerm=1000).
%
% Options:
%   method       : 'cca' for CCA only, or 'stack', 'sum' or 'separate'
%                  for CCA followed by ICA ('cca+ica', 'ccaica' and 'ica'
%                  are the same as 'stack'). In all cases, the test is that
%                  of the CCA, as in Winkler et al. (2020). The ICA is done
%                  only at the end, once, on the canonical pairs that are
%                  significant at the level alpha, which it rotates into
%                  independent components. With 'stack' and 'sum', the left
%                  and right canonical variables are combined (stacked or
%                  summed) into a single ICA; with 'separate', the ICA is
%                  done separately for each side. The resulting components
%                  are then paired and sorted with todiag. Default: 'cca'
%   alpha        : Test level: the canonical pairs with FWER-corrected
%                  p-value <= alpha are subjected to the ICA. Only used with
%                  the ICA methods. Default: 0.05
%   numPCs       : Number of PCA components to retain, for both sides,
%                  or {numPCsY,numPCsX} to set each side separately.
%                  Integers >= 1 are the number of PCs.
%                  Values strictly between 0 and 1 are the fraction
%                  of variance explained (note that 1 means one PC,
%                  not 100% of the variance).
%                  0 means the number is determined automatically
%                  using the Wachter method.
%                  [] means all (100% of variance) are retained.
%                  Default: []
%   numPerm      : Number of permutations, or a permutation set.
%                  A permutation set is a matrix with one permutation
%                  per column, with N' rows (the number of columns of
%                  Qz, i.e., N minus the rank of Z; with Theil, the
%                  number of rows kept by the selection for Y). Only Y
%                  is permuted. The first column is ignored: the first
%                  permutation is always the identity.
%                  This can be produced with palm_quickperms.m.
%                  Default: 1
%   normalize    : Normalize Y and X to unit variance before the PCA?
%                  Default: false
%   numLoadFWER  : FWER-correct the p-values of the loadings across
%                  the first k components: an integer k, or 'auto' to
%                  correct each component's loadings across it and all
%                  earlier ones. 0 means no correction (p-values for the
%                  loadings are uncorrected). Default: 0
%   selMatrix    : Residualisation method: [] for Huh-Jhun, a selection
%                  matrix for Theil, or -1 for Theil with automatic
%                  selection. For each side separately, use {SelY,SelX}
%                  (Y with Z, X with W). Default: []
%   Ref          : {Uref,Vref}: reference signals for the components,
%                  N by nRef each. How they are used depends on refMode.
%                  In all cases, the sign of each component is set so
%                  that it correlates positively with the reference it
%                  matches (U and V jointly). numPCs is raised (with a
%                  warning) on a side that would keep fewer components
%                  than there are references. Default: {} (none)
%   refMode      : How the references are used with the ICA methods:
%                  'align': the ICA runs unreferenced (RobustICA), and the
%                  references are used only afterwards to set the signs
%                  (and the order, with orderByRef) of the components.
%                  'guide': the references guide the ICA (ICA with reference,
%                  palm_icaref). Only the part of each reference that lies
%                  in the space of the significant canonical pairs is used.
%                  If there are more references than significant pairs,
%                  those best represented in that space are used (with a
%                  warning).
%                  With 'cca' there is no ICA to guide, so the references
%                  are only used as with 'align' ('guide' gives a warning).
%                  Default: 'align'
%   orderByRef   : Return the components in reference order? If true
%                  (requires Ref), component j is the one that
%                  matches reference j (U and V jointly, as for the signs),
%                  for j = 1..nRef; any further components follow by
%                  canonical correlation. If false, all components are
%                  sorted by canonical correlation. Inference is
%                  unaffected: it is done in correlation order, and all
%                  outputs (p-values included) are reordered together at
%                  the end; in such case the p-values need not be strictly
%                  increasing. The independent components are reordered in
%                  the same way. Use with caution as this is atypical.
%                  Default (and recommended): false
%   quiet        : Suppress the progress messages? Warnings and errors
%                  are still shown. Default: false
%   semiOrtho    : Precomputed semi-orthogonal matrix for the
%                  residualisation, Qz (N by N'), as from
%                  palm_semiortho(Z,selMatrix), or {Qz,Qw} to give one
%                  for each side (Y with Z, X with W). A single matrix
%                  is used for both sides, so it requires W to be the
%                  same as Z. Computing these matrices forms N by N
%                  matrices, which is slow for large N; giving them
%                  saves that time when palm_cacic is called many times
%                  with the same nuisance variables (e.g., in a
%                  permutation or cross-validation loop). The results
%                  are the same as when they are computed internally.
%                  With Theil, they must have been computed with the
%                  same selection (selMatrix is then not used again).
%                  Default: {} (computed internally)
%
% Output: 
%   result       : A struct with fields:
%     pvals      : FWER-corrected p-values of the canonical components
%                  (closure).
%     cc         : Canonical correlations.
%     A, B       : Canonical coefficients for the residualised Y and X
%                  (Ny by K and Nx by K).
%     U, V       : Canonical variables (N by K each).
%     Arot, Brot : Full rotations for the residualised Y and X (Ny by Ny'
%                  and Nx by Nx', where Ny' and Nx' are the numbers of
%                  PCA components kept): their first K columns are A and B,
%                  and the remaining ones span the rest of the space.
%                  Applied to the data, column k:end gives the data with
%                  the canonical variables 1..k-1 removed, as used in the
%                  sequential test.
%     pLoadY, pLoadX : p-values of the loadings of the canonical
%                  components, for Y and X.
%     kSig       : Number of canonical pairs with p-value <= alpha.
%     ccica      : Correlations of the pairs of independent components
%                  (1 by kSig). With 'cca', it is empty, as are the next.
%     Aica, Bica : Coefficients of the independent components for the
%                  residualised Y and X (Ny by kSig and Nx by kSig).
%     Uica, Vica : Independent components (N by kSig each).
%                  These are the same as in extrasY.ica{kSig} and
%                  extrasX.ica{kSig} (see below).
%     Qz, Qw     : Semi-orthogonal residualisation matrices.
%     extrasY, extrasX : Extra PCA/GLM information (includes Aqp/Bqp, which
%                  are the coefficients in the PCA residualised space).
%                  They also include ica, a cell array (1 by kSig) with
%                  the independent components from the ICA of the first k
%                  canonical pairs, for each k = 1..kSig, i.e., for any
%                  test level at which only the first k pairs would be
%                  significant. For Y, ica{k} is a struct with fields
%                  A (Ny by k), the coefficients for the residualised Y;
%                  Aqp, likewise in the PCA residualised space; U (N by k),
%                  the independent components; R (k by k), the rotation of
%                  the first k canonical variables (in correlation order,
%                  i.e., before any reordering with orderByRef) that gives
%                  them; cc, the correlations of the pairs; and load
%                  (Ny by k), the loadings, i.e., the correlations between
%                  the residualised Y and the independent components (no
%                  p-values are computed for these). For X, the fields are
%                  B, Bqp, V, R, cc and load. With 'cca', ica is empty.
%
% _____________________________________
% Anderson M. Winkler
% Univ. of Texas Rio Grande Valley
% Jun/2022 (first version)
% Dec/2026 (this version)
% http://brainder.org

% - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
% PALM -- Permutation Analysis of Linear Models
% Copyright (C) 2015 Anderson M. Winkler
%
% This program is free software: you can redistribute it and/or modify
% it under the terms of the GNU General Public License as published by
% the Free Software Foundation, either version 3 of the License, or
% any later version.
%
% This program is distributed in the hope that it will be useful,
% but WITHOUT ANY WARRANTY; without even the implied warranty of
% MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
% GNU General Public License for more details.
%
% You should have received a copy of the GNU General Public License
% along with this program.  If not, see <http://www.gnu.org/licenses/>.
% - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

% Parse inputs
narginchk(4,Inf);
opts        = parseopts(varargin);
method      = lower(char(opts.method));
numPerm     = opts.numPerm;
normalize   = opts.normalize;
numLoadFWER = opts.numLoadFWER;
alpha       = opts.alpha;
if ~isscalar(alpha) || ~isreal(alpha) || alpha < 0 || alpha > 1
    error('alpha must be a number between 0 and 1.');
end
orderByRef  = opts.orderByRef;
quiet       = opts.quiet;
if ~isscalar(quiet) || ~(islogical(quiet) || isnumeric(quiet))
    error('quiet must be true or false.');
end
quiet = logical(quiet);
[QY,QX] = perside(opts.semiOrtho,'semiOrtho');
checksemiortho(QY,Z,'Y','Z');
checksemiortho(QX,W,'X','W');
refMode     = opts.refMode;
[numPCsY,numPCsX] = perside(opts.numPCs,'numPCs');
[SelY,SelX]       = perside(opts.selMatrix,'selMatrix');
if isempty(opts.Ref)
    Uref = []; Vref = [];
elseif iscell(opts.Ref) && numel(opts.Ref) == 2
    Uref = opts.Ref{1}; Vref = opts.Ref{2};
else
    error('Ref must be a cell array {Uref,Vref}.');
end
if ~any(strcmp(method,{'cca','sum','stack','separate','ica','cca+ica','ccaica'}))
    error('Unknown method: ''%s''. Use ''cca'', ''stack'', ''sum'' or ''separate''.',method);
end
isbadnumpcs = @(n) ~isempty(n) && (~isscalar(n) || ~isreal(n) || ~isfinite(n) || n < 0 || (n >= 1 && n ~= round(n)));
if isbadnumpcs(numPCsY) || isbadnumpcs(numPCsX)
    error('numPCs must be [], 0, a fraction between 0 and 1, or a positive integer (for each side).');
end
if ischar(numLoadFWER) || isstring(numLoadFWER)
    if ~strcmpi(numLoadFWER,'auto')
        error('numLoadFWER must be ''auto'' or a non-negative integer.');
    end
    numLoadFWER = 'auto';
elseif ~isscalar(numLoadFWER) || ~isreal(numLoadFWER) || numLoadFWER < 0 || numLoadFWER ~= round(numLoadFWER)
    error('numLoadFWER must be ''auto'' or a non-negative integer.');
end
if xor(isempty(Uref),isempty(Vref))
    error('Ref must have both Uref and Vref, i.e., {Uref,Vref}.');
end
if ~isempty(Uref) && (size(Uref,1) ~= size(Y,1) || size(Vref,1) ~= size(X,1) || size(Uref,2) ~= size(Vref,2))
    error('Uref and Vref must be N by nRef, with the same nRef for both.');
end
if isempty(orderByRef), orderByRef = false; end
if ~isscalar(orderByRef) || ~(islogical(orderByRef) || isnumeric(orderByRef))
    error('orderByRef must be true or false.');
end
orderByRef = logical(orderByRef);
if orderByRef && isempty(Uref)
    error('orderByRef requires references (Ref).');
end
if isempty(refMode), refMode = 'align'; end
if ~(ischar(refMode) || isstring(refMode)) || ~any(strcmpi(refMode,{'align','guide'}))
    error('refMode must be ''align'' or ''guide''.');
end
refMode = lower(char(refMode));
if strcmp(refMode,'guide') && strcmp(method,'cca')
    warning(['refMode ''guide'' has no effect with method ''cca'' (there is no ICA ' ...
        'to guide); the references only set the signs (and order, with orderByRef).']);
end
guide = ~isempty(Uref) && strcmp(refMode,'guide') && ~strcmp(method,'cca');
isconst = @(R) all(bsxfun(@eq,R,R(1,:)),1);
if ~isempty(Uref) && (any(isconst(Uref)) || any(isconst(Vref)))
    error('References must not be constant: Uref columns %s, Vref columns %s are.', ...
        mat2str(find(isconst(Uref))),mat2str(find(isconst(Vref))));
end

% Add RobustICA to the path (for standalone use; otherwise it is
% already added by palm_checkprogs.m). Only if not there yet, as
% addpath is slow, and this function may be called many times.
if exist('robustica','file') ~= 2
    [mpth,~,~] = fileparts(mfilename('fullpath'));
    addpath(fullfile(mpth,'lib','robustica'));
end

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

% Dimensionality reduction. Each side keeps at least as many components
% as there are references so that every reference can have a pair.
% The semi-orthogonal matrix for Y (Qz) is computed in palm_pca, unless
% it was given (semiOrtho). Computing it forms N by N matrices, which is
% slow for large N. If W is the same as Z, with the same selection, then
% Qw is the same as Qz, so it is reused rather than computed again.
nRef = size(Uref,2);
[Yqp,LY,extrasY] = pcaside(Y,Z,numPCsY,normalize,SelY,nRef,'Y','numPCs for Y',QY); % Qz'*Y*pinv(extrasY.glm_std_res) = Yqp*LY'
Qz = extrasY.semi_ortho;
if isempty(QX) && isequal(W,Z) && isequal(SelX,SelY)
    QX = Qz; % reuse: same nuisance and selection on both sides
end          % otherwise as given, or [] to compute it in palm_pca
[Xqp,LX,extrasX] = pcaside(X,W,numPCsX,normalize,SelX,nRef,'X','numPCs for X',QX); % Qw'*X*pinv(extrasX.glm_std_res) = Xqp*LX'
Qw = extrasX.semi_ortho;

% These Nnew are same as N' = N-rank(Z) if Z is full rank,
% and are used to scale CCA outputs to have unit variance.
NnewY  = size(Qz,2);
NnewX  = size(Qw,2);

% If numPerm is a matrix, use it as set of permutation indices
if numel(numPerm) > 1
    Pset    = numPerm;
    numPerm = size(Pset,2);
else
    Pset    = [];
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
% align the components or guide the ICA, and do not discard any.
K = min(rank(Qz*Yqp),rank(Qw*Xqp));
if ~ischar(numLoadFWER) && numLoadFWER > K
    warning('numLoadFWER = %d is larger than the number of canonical components (%d); using %d.',numLoadFWER,K,K);
    numLoadFWER = K;
end
if nRef > K
    error(['%d references were given, but the data support only %d canonical ' ...
        'components (after residualisation and PCA). Supply fewer references.'],nRef,K);
end

% Residualised data, used for the loadings. Computed as Qz*(Qz'*Y),
% not Qz*Qz'*Y, which would form an N by N matrix.
QzQzY = Qz*(Qz'*Y);
QwQwX = Qw*(Qw'*X);

% Initial CCA, on the unpermuted data, as in Winkler et al. (2020).
% Besides the canonical coefficients, keep the full rotations that take
% the data to the canonical axes (all directions, not only the K
% components), in the same order as the components (descending
% correlation). If there are references, align the signs with them.
[cc,extrasY.Aqp,extrasX.Bqp,U1,V1] = cca(Qz*Yqp,Qw*Xqp,NnewY,NnewX);
if ~isempty(Uref)
    [~,s] = refmatch(Uref,Vref,U1,V1);
    S = diag(s);
    extrasY.Aqp = extrasY.Aqp*S;
    extrasX.Bqp = extrasX.Bqp*S;
    U1 = U1*S;
    V1 = V1*S;
end
Arot   = [extrasY.Aqp null(extrasY.Aqp')];
Brot   = [extrasX.Bqp null(extrasX.Bqp')];
QzYrot = Qz*(Yqp*Arot); % column k (k <= K) is the k-th canonical variable
QwXrot = Qw*(Xqp*Brot);

% For each permutation
tic
for p = 1:numPerm
    if ~quiet
        fprintf('Permutation %d/%d: ',p,numPerm);
    end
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

    % This is the "sequential" way, as in Winkler et al. (2020)
    % For the k-th component, the observed canonical variables 1..k-1
    % are removed (only the columns k:end of the rotated data are kept)
    % before permuting, then the CCA is done on what remains. The
    % earlier components thus act as nuisance and are not permuted
    % together with the rest; they are only tested anyway if they were
    % significant (step-down). The statistic is Wilks' lambda over all
    % the components of this reduced problem. For the loadings, the
    % coefficients of the first pair of the reduced problem are applied
    % to the unpermuted data, as in permloads.m (PermCCA).
    QzYrotP = Qz*(Yqp(idxY,:)*Arot);
    QwXrotP = Qw*(Xqp(idxX,:)*Brot);
    Ts    = zeros(1,K);
    Uperm = zeros(size(QzYrot,1),K);
    Vperm = zeros(size(QwXrot,1),K);
    for k = 1:K
        if ~quiet
            fprintf('%d ',k);
        end
        [ccs,Aps,Bps] = cca(QzYrotP(:,k:end),QwXrotP(:,k:end),NnewY,NnewX);
        Tk    = wilks(ccs); % test statistic
        Ts(k) = Tk(1);
        Uperm(:,k) = QzYrot(:,k:end)*Aps(:,1);
        Vperm(:,k) = QwXrot(:,k:end)*Bps(:,1);
    end
    if ~quiet
        fprintf('\n');
    end

    % Loadings
    Lload = abs(bcorr(QzQzY,Uperm));
    Rload = abs(bcorr(QwQwX,Vperm));

    % Keep the results of the 1st permutation
    if p == 1
        T1     = Ts;
        Lload1 = Lload;
        Rload1 = Rload;
        pvals  = zeros(1,K);
        Lcnt   = zeros(size(Lload));
        Rcnt   = zeros(size(Rload));
    end

    % Increment counter for the p-value
    pvals = pvals + (T1 <= Ts);

    % Increment counters for the p-values of the loadings
    if strcmpi(numLoadFWER,'auto')
        for k = 1:K
            idx = 1:k;
            Lcnt(:,k) = Lcnt(:,k) + (max(max(Lload(:,idx),[],1),[],2) >= Lload1(:,k));
            Rcnt(:,k) = Rcnt(:,k) + (max(max(Rload(:,idx),[],1),[],2) >= Rload1(:,k));
        end
    elseif numLoadFWER
        idx = 1:numLoadFWER;
        Lcnt = Lcnt + (max(max(Lload(:,idx),[],1),[],2) >= Lload1);
        Rcnt = Rcnt + (max(max(Rload(:,idx),[],1),[],2) >= Rload1);
    else
        Lcnt = Lcnt + (Lload >= Lload1);
        Rcnt = Rcnt + (Rload >= Rload1);
    end
end
if numPerm > 1 && ~quiet
    fprintf('Time per permutation: %g\n', toc/numPerm);
end

% Compute the p-values
pvals = cummax(pvals/numPerm,2);
pLoadY = Lcnt/numPerm;
pLoadX = Rcnt/numPerm;
if ~ischar(numLoadFWER) && numLoadFWER
    pLoadY(:,numLoadFWER+1:end) = NaN;
    pLoadX(:,numLoadFWER+1:end) = NaN;
end

% Number of canonical pairs significant at the level alpha. As the
% p-values are non-decreasing, these are the first kSig pairs.
kSig = sum(pvals <= alpha);

% ICA of the significant canonical pairs (not with 'cca'). This is done
% on the unpermuted data, after the test, so the p-values are those of
% the CCA. The ICA only rotates the canonical variables within the space
% of the significant pairs; the independent components are then paired
% and sorted with todiag, and their signs aligned with the references,
% if any. It is done for the first k pairs, for each k = 1..kSig, so that
% the independent components are available for any test level that
% would make only the first k pairs significant (extrasY.ica{k} and
% extrasX.ica{k}). With a single pair there is nothing to rotate.
extrasY.ica = cell(1,0);
extrasX.ica = cell(1,0);
if ~strcmp(method,'cca')
    if guide && nRef > 2 && kSig >= 2
        warning(['There are %d references; for the ICA of the first k canonical pairs ' ...
            'with k < %d, only the k references best represented in their space are used.'],nRef,nRef);
    end
    if ~quiet && kSig >= 2
        fprintf('ICA of the first k significant canonical pairs, k = 2..%d\n',kSig);
    end
    for k = 1:kSig
        if k == 1
            Ru = 1; Rv = 1; cck = cc(1);
        else
            [cck,Ru,Rv] = icarot(U1(:,1:k),V1(:,1:k),NnewY,NnewX,method,Uref,Vref,guide);
        end
        extrasY.ica{k}.Aqp = extrasY.Aqp(:,1:k)*Ru;
        extrasX.ica{k}.Bqp = extrasX.Bqp(:,1:k)*Rv;
        extrasY.ica{k}.R   = Ru;
        extrasX.ica{k}.R   = Rv;
        extrasY.ica{k}.cc  = cck;
        extrasX.ica{k}.cc  = cck;
    end
end

% Canonical variables from residualised data after PCA:
%Uqp = Qz*Yqp*Aqp;
%Vqp = Qw*Xqp*Bqp;

% Canonical coefficients/variables that refer to residualised data before PCA:
A = pinv(LY')*extrasY.Aqp;
B = pinv(LX')*extrasX.Bqp;
U = bsxfun(@rdivide,QzQzY,extrasY.glm_std_res)*A;
V = bsxfun(@rdivide,QwQwX,extrasX.glm_std_res)*B;
Arot = pinv(LY')*Arot;
Brot = pinv(LX')*Brot;
for k = 1:numel(extrasY.ica)
    extrasY.ica{k}.A = pinv(LY')*extrasY.ica{k}.Aqp;
    extrasX.ica{k}.B = pinv(LX')*extrasX.ica{k}.Bqp;
    extrasY.ica{k}.U = bsxfun(@rdivide,QzQzY,extrasY.glm_std_res)*extrasY.ica{k}.A;
    extrasX.ica{k}.V = bsxfun(@rdivide,QwQwX,extrasX.glm_std_res)*extrasX.ica{k}.B;
end

% Reorder the components to follow the references, if requested,
% using the same matching as the sign alignment
if orderByRef
    ord = refmatch(Uref,Vref,U1,V1);       % component matched to each reference
    ord = [ord setdiff(1:K,ord,'stable')]; % the rest, by correlation
    pvals  = pvals(:,ord);
    cc     = cc(:,ord);
    A      = A(:,ord);
    B      = B(:,ord);
    U      = U(:,ord);
    V      = V(:,ord);
    pLoadY = pLoadY(:,ord);
    pLoadX = pLoadX(:,ord);
    extrasY.Aqp = extrasY.Aqp(:,ord);
    extrasX.Bqp = extrasX.Bqp(:,ord);
    Arot(:,1:K) = Arot(:,ord);
    Brot(:,1:K) = Brot(:,ord);
    % Likewise for the independent components, for each k; there may be
    % fewer of them than references, so some references have no match
    for k = 1:numel(extrasY.ica)
        ord = refmatch(Uref,Vref,Qz*(Yqp*extrasY.ica{k}.Aqp),Qw*(Xqp*extrasX.ica{k}.Bqp));
        ord = ord(ord > 0);
        ord = [ord setdiff(1:k,ord,'stable')];
        extrasY.ica{k}.Aqp = extrasY.ica{k}.Aqp(:,ord);
        extrasX.ica{k}.Bqp = extrasX.ica{k}.Bqp(:,ord);
        extrasY.ica{k}.A   = extrasY.ica{k}.A(:,ord);
        extrasX.ica{k}.B   = extrasX.ica{k}.B(:,ord);
        extrasY.ica{k}.U   = extrasY.ica{k}.U(:,ord);
        extrasX.ica{k}.V   = extrasX.ica{k}.V(:,ord);
        extrasY.ica{k}.R   = extrasY.ica{k}.R(:,ord);
        extrasX.ica{k}.R   = extrasX.ica{k}.R(:,ord);
        extrasY.ica{k}.cc  = extrasY.ica{k}.cc(:,ord);
        extrasX.ica{k}.cc  = extrasX.ica{k}.cc(:,ord);
    end
end

% Loadings of the independent components: correlations with the
% residualised data (after any reordering above)
for k = 1:numel(extrasY.ica)
    extrasY.ica{k}.load = bcorr(QzQzY,extrasY.ica{k}.U);
    extrasX.ica{k}.load = bcorr(QwQwX,extrasX.ica{k}.V);
end

% The independent components at the test level alpha (k = kSig)
if isempty(extrasY.ica)
    ccica = zeros(1,0);
    Aica  = zeros(size(A,1),0);
    Bica  = zeros(size(B,1),0);
    Uica  = zeros(size(U,1),0);
    Vica  = zeros(size(V,1),0);
else
    ccica = extrasY.ica{end}.cc;
    Aica  = extrasY.ica{end}.A;
    Bica  = extrasX.ica{end}.B;
    Uica  = extrasY.ica{end}.U;
    Vica  = extrasX.ica{end}.V;
end

% Pack outputs
result.pvals  = pvals;
result.cc     = cc;
result.A      = A;
result.B      = B;
result.U      = U;
result.V      = V;
result.Arot   = Arot;
result.Brot   = Brot;
result.pLoadY = pLoadY;
result.pLoadX = pLoadX;
result.kSig   = kSig;
result.ccica  = ccica;
result.Aica   = Aica;
result.Bica   = Bica;
result.Uica   = Uica;
result.Vica   = Vica;
result.Qz     = Qz;
result.Qw     = Qw;
result.extrasY  = extrasY;
result.extrasX  = extrasX;
end

% =================================================================
function opts = parseopts(args)
% Options from name-value pairs and/or a struct (pairs override the
% struct). Names are case-insensitive. Unset options get the defaults.
opts.method       = 'cca';
opts.numPCs       = [];
opts.numPerm      = 1;
opts.normalize    = false;
opts.numLoadFWER  = 0;
opts.alpha        = 0.05;
opts.selMatrix    = [];
opts.Ref          = {};
opts.refMode      = 'align';
opts.orderByRef   = false;
opts.quiet        = false;
opts.semiOrtho    = {};
names = fieldnames(opts);
if ~isempty(args) && isstruct(args{1})
    given = args{1};
    args  = args(2:end);
    gnames = fieldnames(given);
    for i = 1:numel(gnames)
        opts.(optname(gnames{i},names)) = given.(gnames{i});
    end
end
if mod(numel(args),2)
    error('Options must come in name-value pairs (or as a struct, before any pairs).');
end
for i = 1:2:numel(args)
    if ~(ischar(args{i}) || (isstring(args{i}) && isscalar(args{i})))
        error('Option names must be text; argument %d is not.',i+4);
    end
    opts.(optname(char(args{i}),names)) = args{i+1};
end
end

% =================================================================
function name = optname(name,names)
% Match an option name, case-insensitively, against the valid ones.
idx = find(strcmpi(name,names));
if isempty(idx)
    error('Unknown option ''%s''. Valid options are: %s.',name,strjoin(names',', '));
end
name = names{idx};
end

% =================================================================
function checksemiortho(Q,Z,side,zname)
% Check that a given semi-orthogonal matrix matches the nuisance
% variables: N rows, N - rank(Z) columns, and orthogonal to Z.
if isempty(Q) || isempty(Z)
    return
end
N = size(Z,1);
if size(Q,1) ~= N || size(Q,2) ~= N - rank(Z)
    error(['semiOrtho for %s must be N by N'' (%d by %d, with N'' = N - rank(%s)), ' ...
        'but it is %d by %d.'],side,N,N-rank(Z),zname,size(Q,1),size(Q,2));
end
if norm(Q'*Z,'fro') > 1e-8*max(norm(Z,'fro'),1)
    error(['semiOrtho for %s is not orthogonal to %s: it was computed for ' ...
        'other nuisance variables.'],side,zname);
end
end

% =================================================================
function [forY,forX] = perside(val,name)
% An option that can be set for both sides at once, or as {forY,forX}.
if iscell(val)
    switch numel(val)
        case 0
            forY = []; forX = [];
        case 1
            forY = val{1}; forX = val{1};
        case 2
            forY = val{1}; forX = val{2};
        otherwise
            error('%s must be a value, or a cell array with 1 or 2 elements {forY,forX}.',name);
    end
else
    forY = val; forX = val;
end
end

% =================================================================
function [Yqp,LY,extras] = pcaside(Y,Z,numPCs,normalize,Sel,nRef,side,argname,Q)
% Residualise one side against its nuisance and reduce it with PCA,
% keeping the number of components requested by numPCs ([] for all,
% 0 for Wachter, a fraction for variance explained, or an integer),
% but never fewer than nRef, the number of references.
% Q is passed to palm_pca: [] to compute the semi-orthogonal matrix,
% or a matrix to reuse one already computed.
if numPCs == 0
    [Yqp,LY,~,extras] = palm_pca(Y,0,Z,normalize,Sel,Q);
    nComp = size(Yqp,2);
    if nComp >= nRef
        return
    end
    % Too few: redo with all components, so more can be kept below
    [Yqp,LY,~,extras] = palm_pca(Y,rank(Y),Z,normalize,Sel,Q);
else
    [Yqp,LY,~,extras] = palm_pca(Y,rank(Y),Z,normalize,Sel,Q);
    if isempty(numPCs)
        nComp = size(Yqp,2);
    elseif numPCs >= 1
        nComp = min(numPCs,size(Yqp,2)); % residualisation may leave fewer than rank(Y)
    else % fraction of variance explained
        nComp = find(cumsum(extras.variance_explained') >= numPCs,1);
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
% The usual CCA.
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
function [cc,Ru,Rv] = icarot(Umix,Vmix,dfY,dfX,method,Uref,Vref,guide)
% Given the left and right canonical variables (Umix and Vmix, N by k
% each), combine them using one of two methods, 'stack' or 'sum', and
% do an ICA; with 'separate', they are not combined: one ICA is done for
% each side, with its own unmixing. Return the rotations (Ru and Rv,
% k by k) such that Umix*Ru and Vmix*Rv are the separated sources, and
% the diagonal of their correlation (cc). Sources are sorted such that
% their correlation has a dominant diagonal. If guide is true, the
% references guide the ICA (palm_icaref); in any case, they are used at
% the end to align the signs.
k = size(Umix,2);
if guide
    % Only the part of the references in the space of the canonical
    % variables can guide their rotation. palm_icaref can't use more
    % references than there are sources; if there are more, keep those
    % best represented in this space (the caller warns about it).
    Urefk = Umix*(Umix\Uref);
    Vrefk = Vmix*(Vmix\Vref);
    if size(Uref,2) > k
        Urefc = bsxfun(@minus,Uref,mean(Uref,1));
        Vrefc = bsxfun(@minus,Vref,mean(Vref,1));
        r2    = sum(Urefk.^2,1)./sum(Urefc.^2,1) + sum(Vrefk.^2,1)./sum(Vrefc.^2,1);
        [~,o] = sort(r2,'descend');
        Urefk = Urefk(:,o(1:k));
        Vrefk = Vrefk(:,o(1:k));
    end
else
    Urefk = [];
    Vrefk = [];
end
switch method
    case 'sum'
        UVmix = Umix+Vmix;
        UVref = Urefk+Vrefk;
    case {'stack','ica','cca+ica','ccaica'}
        UVmix = vertcat(Umix,Vmix);
        UVref = vertcat(Urefk,Vrefk);
end
if strcmp(method,'separate')
    % One ICA for each side. The two are independent of each other,
    % so their order and signs are arbitrary; todiag below pairs them.
    if isempty(Urefk)
        [~,mixU,~,~] = robustica(Umix',{'prewhi',false});
        [~,mixV,~,~] = robustica(Vmix',{'prewhi',false});
    else
        % palm_icaref returns the referenced sources first, in reference order
        [~,mixU,~] = palm_icaref(Umix',Urefk','nIC',k,'nPCA','full');
        [~,mixV,~] = palm_icaref(Vmix',Vrefk','nIC',k,'nPCA','full');
    end
    Ru = inv(mixU');
    Rv = inv(mixV');
else
    if isempty(Urefk)
        [~,mixUV,~,~] = robustica(UVmix',{'prewhi',false});
    else
        % palm_icaref returns the referenced sources first, in reference order
        [~,mixUV,~] = palm_icaref(UVmix',UVref','nIC',k,'nPCA','full');
    end
    Ru = inv(mixUV');
    Rv = Ru;
end
Ru = Ru*sqrt((dfY-1)/dfY);
Rv = Rv*sqrt((dfX-1)/dfX);
[cc,idxU,idxV,signflip] = todiag(bcorr(Umix*Ru,Vmix*Rv));
cc = abs(diag(cc))'; % todiag keeps the signs, which signflip then removes
Ru = Ru(:,idxU)*signflip;
Rv = Rv(:,idxV);
if ~isempty(Uref)
    % Align signs with the references
    [~,s] = refmatch(Uref,Vref,Umix*Ru,Vmix*Rv);
    Ru = Ru*diag(s);
    Rv = Rv*diag(s);
end
end

% =================================================================
function [ord,s] = refmatch(Uref,Vref,U,V)
% Match components (columns of U and V) to references (columns of
% Uref and Vref), one to one, greedily on |corr(Uref,U) + corr(Vref,V)|.
% The sum is signed, so U and V must agree on the sign of a match.
% Returns ord, where ord(j) is the component matched to reference j,
% and s, with the sign that makes each matched component correlate
% positively with its reference (1 for components left unmatched).
% The first n = min(nRef,K) pairs returned by todiag, (idxR(i),idxC(i)),
% are the matches, so ord and s are read from them; the signs come
% from C itself, since todiag only sees the absolute values.
C = bcorr(Uref,U) + bcorr(Vref,V);
C(~isfinite(C)) = 0; % e.g., constant references
[~,idxR,idxC] = todiag(C); % todiag matches on absolute values
n   = min(size(C));
ord = zeros(1,size(C,1));
ord(idxR(1:n)) = idxC(1:n);
s   = ones(1,size(C,2));
s(idxC(1:n)) = sign(C(sub2ind(size(C),idxR(1:n),idxC(1:n))));
s(s == 0) = 1;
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
% 
% % =================================================================
% function X = center(X)
% % Mean center a matrix and remove constant columns.
% icte = sum(diff(X,1,1).^2,1) == 0;
% X = bsxfun(@minus,X,mean(X,1));
% X(:,icte) = [];
% end