function [S, H, info] = palm_icaref(X, R, varargin)
%IICA with reference (constrained ICA, parallel fixed-point).
%
%   [S, H] = ICAREF(X, R) extracts from X the maximally independent sources
%   that are closest to the reference signals R.
%
%   X   m-by-T.  m features, one per row; T samples, one per column.
%   R   l0-by-T.  l0 reference signals, one per row, on the same sample
%       grid as the columns of X.  The mean and scale of R are irrelevant:
%       each row is centred and scaled to unit variance internally.  R may
%       be [], and with the nIC option there may be fewer references than
%       components; see UNITS WITHOUT A REFERENCE below.
%   S   l-by-T.  Estimated sources, unit variance.  The first l0 rows
%       correspond to the rows of R, in that order, each signed so that
%       corr(S(i,:), R(i,:)) > 0.  Any further rows are unconstrained,
%       ordered by negentropy and signed so that the sample of largest
%       magnitude is positive.
%   H   m-by-l.  Mixing matrix, X ~ H*S + mean(X,2).  This is a rank-l fit:
%       only the l requested sources are estimated, so H*S does not
%       reproduce X in full unless l equals the whitened dimension.
%
%   [S, H, INFO] = ICAREF(...) also returns diagnostics; see INFO below.
%
%   OPTIONS, given as name-value pairs:
%
%     'nPCA'          PCA dimension used before ICA.  Default [] retains
%                     99.9% of the variance, the criterion of Lin et al.
%                     (2010).  Must be at least l.  Note that this is a
%                     variance criterion and not a model-order criterion:
%                     it can drop a genuine source of small variance, which
%                     is exactly the kind Liu et al. (2012) use this method
%                     to find.  Set it explicitly whenever the number of
%                     sources is known or can be estimated, and check
%                     info.nPCA when it is not.  Pass 'full' to keep every
%                     direction of non-zero variance, which disables the
%                     reduction entirely; see IS WHITENING REQUIRED below.
%     'TargetCorr'    Initial closeness target, as a correlation in (0,1).
%                     Default 0.995, i.e. xi = 2 - 2*0.995 = 0.01, the
%                     initial threshold used by Lin et al. (2010).
%     'Xi'            Initial closeness threshold, overriding TargetCorr.
%     'XiSchedule'    'relax' (default) multiplies xi by XiFactor after
%                     each stage, stopping before xi reaches 2, at which
%                     point the constraint could no longer bind.
%                     'fixed' holds the initial xi throughout.
%     'XiFactor'      Multiplier for the relaxation.  Default 100 (ibid.).
%     'Gamma'         Penalty parameter in the multiplier update.
%                     Default 1.  See NOTE ON GAMMA below.
%     'SignInvariant' true (default) re-aligns the sign of each reference
%                     to its own output every iteration, so that a
%                     reference of opposite polarity attracts instead of
%                     repelling.  Set false to treat the sign of R as
%                     meaningful.
%     'RhoTol'        Gate on the negentropy weight, in units of its own
%                     sampling standard error.  Default 2.  A unit whose
%                     |rho| falls below RhoTol standard errors is not
%                     detectably non-Gaussian, so the negentropy term is
%                     dropped for it and the reference carries it alone.
%                     Set 0 to disable the gate.
%     'nIC'           Total number of components, counting the referenced
%                     ones.  Default is one per reference, or the whitened
%                     dimension when R is empty.  Must satisfy
%                     size(R,1) <= nIC <= nPCA.  Any component beyond the
%                     references is unconstrained.
%     'Restarts'      Number of random starts for the unconstrained units
%                     only.  Default 1.  The start attaining the greatest
%                     total negentropy is kept.  Referenced units are
%                     unaffected and identical across restarts.
%     'Init'          'reference' (default) starts each weight vector at
%                     the whitened projection of its own reference.
%                     'random' starts from a random orthonormal basis.
%     'MaxIter'       Iteration cap for the final, relaxed stage.  1000.
%     'StageIter'     Iteration cap for each earlier stage.  100.
%     'Tol'           Convergence tolerance on 1 - min|diag(W_new*W_old')|.
%                     1e-6.
%     'Verbose'       Print per-stage progress.  false.
%
%   INFO fields:
%
%     free         l-by-1 logical.  True for units that had no reference.
%     negentropy   l-by-1.  The contrast value of each component.  For a
%                  free unit this is what ordered it.
%     gaussian     l-by-1 logical.  True where the negentropy weight fell
%                  below its own sampling error, meaning the component is
%                  not distinguishable from Gaussian.  For a referenced
%                  unit this is a detail of the fit; for a free unit it is
%                  a finding about the result, and should be read.
%     freeIters    iterations used by the unconstrained block.
%     restartNegentropy
%                  total negentropy attained by each restart.  A wide
%                  spread means the unconstrained solution is not stable
%                  and more restarts are warranted.
%     corrSR       l-by-1.  corr(S(i,:), R(i,:)): how close the answer
%                  stayed to the reference it was given.  NaN for a free
%                  unit, which has no reference to be close to.
%     corrSreg     l-by-1, NaN for free units.  corr(S(i,:), Sreg(i,:)).
%                  READ THIS ONE.  If it
%                  is near 1, the closeness constraint dominated and the
%                  result is regression of X on R, not ICA; see WHEN THE
%                  REFERENCE IS ALREADY GOOD below.
%     Sreg         l-by-T.  That second-order baseline, for comparison.
%     kurtosis     l-by-1.  Excess kurtosis of each estimated source.
%     mu           l-by-1.  Final Lagrange multipliers.  Zero means the
%                  closeness constraint was inactive at the solution.
%     stages       struct array, one entry per xi stage, with fields xi,
%                  iters, converged, corrSR, negentropy, mu.  Use it to see
%                  whether the solution moved off the reference as xi was
%                  relaxed, or simply sat on it.
%     converged    true if the final stage met Tol.
%     iters        total iterations over all stages.
%     W            l-by-m unmixing matrix in the original feature space,
%                  so that S = W*(X - mean(X,2)).
%     V            k-by-m whitening matrix.
%     nPCA         PCA dimension actually used.
%     varRetained  fraction of variance retained by the PCA step.
%     gamma        the gamma used.
%     xiStages     the xi schedule used.
%
%   ALGORITHM
%
%   Parallel fixed-point constrained ICA: Lin, Liu, Zheng, Liang & Calhoun
%   (2010), "Semiblind spatial ICA of fMRI using spatial constraints", Hum
%   Brain Mapp 31:1076-1088, equations (12)-(14).  On centred, whitened
%   data x, with y = W*x:
%
%       W     <- <rho>*E{G'(y)x'} - (1/2)*<mu>*E{g'_y(y)x'}
%       w_i   <- w_i/||w_i||                      for each unit i
%       W     <- (W*W')^(-1/2)*W                  symmetric decorrelation
%       mu    <- max(0, mu + gamma*g(y))
%
%   where <.> denotes a diagonal matrix of the vector inside, and
%
%       rho   = E{G(y)} - E{G(v)},  v ~ N(0,1)    sign-carrying
%       G(y)  = exp(-y^2/2),        E{G(v)} = 1/sqrt(2)
%       g(y)  = E{(y-r)^2} - xi                   closeness constraint
%
%   so that, expanding the closeness term on whitened data,
%
%       w     <- rho*E{G'(y)x} - mu*w + mu*E{x*r}
%
%   which is the negentropy ascent direction, a shrinkage, and a pull
%   towards the reference weighted by a multiplier that grows only while
%   the closeness constraint is violated.
%
%   This formulation has no learning rate, needs no second derivatives and
%   no matrix inversion, and is insensitive to initialisation.  It descends
%   from the ICA-R of Lu & Rajapakse (2006), Neurocomputing 69:2244-2257,
%   by way of the fast one-unit algorithm of Lin, Zheng, Yin, Liang &
%   Calhoun (2007), Inf Sci 177:1265-1275, which introduced the two
%   simplifications that make it cheap: pre-whitening, which removes the
%   inverse covariance from the update, and normalising w, which removes
%   the unit-variance equality constraint and its multiplier.
%
%   Barros & Cichocki (2001), Neural Comput 13:1995-2003, is the origin of
%   the argument that strict independence may be relaxed when prior
%   information about a source is available.  Their own algorithm uses a
%   time lag rather than a reference signal and is not implemented here.
%
%   The sign of G is immaterial: replacing G by -G flips both rho and G',
%   leaving the update unchanged.  The form used here, G(y) = exp(-y^2/2),
%   is the one printed by Lin et al. (2007), section 4.
%
%   NOTE ON GAMMA
%
%   Lin et al. (2010) refer only to a "scaled" gamma and never state a
%   value, and neither does any of the other source papers.  The default
%   of 1 was chosen on the synthetic tests in icaref_test.m.  It is not a
%   published figure.
%
%   NOTE ON THE CLOSENESS MEASURE
%
%   Lin et al. (2010) print the closeness measure as e(y,r) = E{y*r}.
%   Taken literally, with g = e - xi, the sign of the update pushes w AWAY
%   from the reference.  It is a slip: Lu & Rajapakse (2006), section 4,
%   give the two valid measures as E{(y-r)^2} and 1/(E{y*r})^2, both of
%   which are MINIMISED at closeness.  This file uses the mean square
%   error, which is what Lin et al. (2007) state explicitly and validate
%   against published SNR and IPI figures.
%
%   Because ||w|| = 1 on whitened data, every y has exactly unit variance,
%   and R is scaled to unit variance internally.  Hence
%
%       E{(y-r)^2} = 2 - 2*corr(y,r)
%
%   exactly, so xi maps to a target correlation as xi = 2 - 2*rho.  A xi of
%   4 or more cannot be violated and leaves the constraint inactive.
%
%   UNITS WITHOUT A REFERENCE
%
%   A unit with no reference simply has mu_i = 0, so its closeness term is
%   absent from the update.  That is a value and not a branch: the cost
%   function, the nonlinearity, the convergence test and the update are the
%   same for every unit, and both kinds are produced by the same code.  The
%   equivalent statement about the data is that a flat reference, once
%   centred, is the zero vector, so mu_i*E{x r_i} vanishes whatever mu_i
%   does.  What remains is
%
%       w <- rho*(E{x G'(y)} - E{G''(y)}w),  normalise,  decorrelate,
%
%   which is symmetric FastICA with the Gaussian nonlinearity.  The
%   reduction is exact, not approximate: at any fixed point W is
%   orthonormal, so the row normalisation is the identity there and the two
%   have the same fixed points.
%
%   The units are solved in two blocks, referenced first and free second,
%   the free ones in the orthogonal complement of the frozen referenced
%   rows.  Solving all of them jointly would also be defensible, and is
%   closer to the symmetric decorrelation of Lin et al. (2010), but it
%   couples the two groups in both directions, and they are not equally
%   well determined: the referenced units are pinned by their constraint
%   and fail in about 3 to 10 per cent of runs, whereas the unconstrained
%   ones stall far more often (see below).  Joint estimation would let the
%   least reliable part of the fit perturb the most reliable part.  Staging
%   runs the coupling the other way, and has the practical consequence that
%   the referenced components do not depend on nIC at all: the test suite
%   checks that S(1:l0,:) is identical, to the last bit, whether nIC is l0
%   or the full dimension.
%
%   Unconstrained units are measurably less reliable than referenced ones.
%   With every source non-Gaussian, recovery is essentially perfect: the
%   worst-matched source comes back at 0.9995 and the Amari index at 0.0085
%   over ten runs of six sources.  Introduce one genuinely Gaussian source
%   and about half of the runs stall with two units at forty-five degrees
%   between a pair of sources, and info.converged does NOT reliably detect
%   it, since a stalled pair can satisfy the tolerance.  This is a known
%   difficulty of symmetric fixed-point ICA rather than anything peculiar
%   to this file, and it is why Restarts exists; use it, and read
%   info.restartNegentropy.
%
%   If what you want is blind ICA and nothing else, a mature FastICA or
%   Infomax implementation is better tested than this one.  The reasons to
%   use icaref for it are a single pipeline, a single set of conventions
%   for H and for the whitening, and the mixed case, in which some
%   components are pinned by references and the rest absorb whatever
%   structure is orthogonal to them.
%
%   IS WHITENING REQUIRED?
%
%   The caller never pre-whitens anything: icaref takes the raw X, whitens
%   internally, and returns info.W in the original feature space, so that
%   S = info.W*(X - mean(X,2)).  No PCA appears in the interface, and the
%   references need not have come from a PCA-based decomposition either;
%   they are just signals on the sample grid.
%
%   Whether the internal whitening changes the answer depends entirely on
%   whether it truncates.  At full rank it does not.  Writing V for a
%   square whitening matrix, V*Cxx*V' = I gives inv(Cxx) = V'*V, so the
%   whitened iteration used here and the unwhitened formulation of Lu &
%   Rajapakse (2006), whose update carries inv(Cxx) explicitly, are the
%   same estimator written in two coordinate systems.  Lin et al. (2007)
%   introduce whitening as one of two speedups, not as a modelling
%   assumption.
%
%   This is testable, and holds numerically.  With 'nPCA', 'full' the
%   estimated sources are invariant to any invertible linear transform of
%   X: running on X and on M*X returns the same S to ten decimal places,
%   and H transforms as M*H, to a relative error of order 1e-14.  Under
%   the truncating default the invariance fails, because keeping the
%   highest-variance directions of a particular X is a statement about the
%   coordinates that X happens to be written in.
%
%   So if your setting forbids dimension reduction before ICA, pass
%   'nPCA', 'full'.  Nothing is discarded, and the result is what the
%   unwhitened formulation would give.  A rank-deficient X is still
%   truncated to its numerical rank, since directions of zero variance
%   cannot be whitened; info.nPCA reports what was kept.
%
%   In the complete case, l = m with 'nPCA', 'full', the least-squares H
%   returned here reduces to inv(info.W) exactly: Cxx*W'*inv(W*Cxx*W')
%   = inv(W) when W is square and invertible.  This was verified to
%   machine precision.  When l < m there is no inverse to take, and H is
%   the least-squares rank-l fit, which reconstructs X better than
%   pinv(info.W) would, since the latter ignores the covariance of X.
%
%   WHEN THE REFERENCE IS ALREADY GOOD
%
%   If the reference is an accurate estimate of the source, for instance a
%   component carried over from another method, and xi is held tight, the
%   mu term dominates and the update collapses towards
%
%       w = inv(Cxx)*E{x*r}
%
%   which is the second-order estimator that Lu & Rajapakse (2006) set out
%   in their section 2.1 as the method ICA-R improves upon.  The result is
%   then regression of X on R wearing the clothes of ICA, and it will
%   reproduce whatever contamination the reference carried.  The default xi
%   schedule guards against this by starting tight, which selects the basin
%   of attraction, and then relaxing to a leash of corr(S,R) >= 0.5, inside
%   which the negentropy term is free to refine the estimate.  The leash
%   never goes slack: at xi >= 2 the constraint cannot bind at all, and the
%   solution then simply drifts away to whichever source is most
%   non-Gaussian, discarding the reference.  info.corrSreg reports how far
%   the answer actually moved away from plain regression.
%
%   OPERATING RANGE
%
%   The leash has a consequence worth knowing before trusting a result.
%   Writing the accuracy of a reference as its correlation with the source
%   it is meant to represent, icaref_test measures, on contaminated
%   references over 6 sources and 2000 samples:
%
%       accuracy   0.9    recovery 0.97, about  3% of runs land elsewhere
%       accuracy   0.7    recovery 0.92, about  9% of runs land elsewhere
%       accuracy   0.6    recovery 0.77, about 30% of runs land elsewhere
%       accuracy   0.5    recovery 0.43, about 73% of runs land elsewhere
%
%   The transition is near 0.6, which is where the source itself sits at
%   the edge of the leash.  Loosening the leash does not move the
%   transition, so it is a property of the problem rather than of the
%   setting: a half-contaminated reference does not determine which basin
%   to descend into.  Lin et al. (2010) place the same threshold at about
%   0.56 and Liu et al. (2012) reach it independently on SNP data, both
%   also reporting that the accuracy of a reference matters far more than
%   its length.
%
%   There is a ceiling at the other end.  ICA estimates a source from
%   finite data with an error of its own, so a reference already more
%   accurate than that cannot be improved upon by this or any method.  In
%   the test above the ceiling is about 0.96, and a reference at 0.99 comes
%   back very slightly degraded.  What icaref should still do there, and
%   does, is beat the regression baseline.
%
%   For a source that is near-Gaussian the negentropy term carries no
%   information at all (see RhoTol) and the reference does all the work.
%   For such a source use 'XiSchedule', 'fixed' with a tight TargetCorr,
%   and be aware that this is then the second-order estimator and not ICA.
%
%   DEVIATIONS FROM THE PUBLISHED EQUATIONS
%
%   Four needed to make the printed algorithm run, each established by the
%   tests in icaref_test, and one extension:
%
%   1  Lin et al. (2010), eq. (12), places the whole of the closeness
%      gradient on the right-hand side, giving a term -mu*w + mu*E{x r}.
%      Since ||E{x r}|| <= 1 always, E{x r} - w has negative inner product
%      with w everywhere, so that iteration walks away from the reference
%      instead of towards it.  The -mu*w belongs on the left, absorbed with
%      k into the normalisation, which is what their remark about scaling
%      rho and mu means.  See the update below.
%
%   2  The negentropy part needs the Hyvarinen (1997) stabilising term
%      -E{G''(y)}*w, which eq. (12) omits although it cites that paper at
%      the step in question.  Without it the contraction factor at a true
%      source is |E{G''}/E{y G'(y)}|, which for a sparse super-Gaussian
%      source is of order ten: the fixed point repels from the right
%      answer.
%
%   3  Eq. (12) determines w only up to sign, and at a super-Gaussian
%      solution the right-hand side is anti-parallel to w, so plain
%      normalisation returns -w forever.  Each row is therefore aligned
%      with its predecessor, which does not change the set of fixed points.
%
%   4  rho is gated on its own sampling error, so that a source which is
%      not detectably non-Gaussian is carried by its reference rather than
%      by noise in E{G'(y)x}.  See RhoTol.
%
%   5  Units without a reference, item 1 of UNITS WITHOUT A REFERENCE
%      above, are an extension.  Lin et al. (2010) always supply a
%      reference for every extracted unit, so there is no precedent in any
%      of the source papers for mu_i = 0, nor for the staging that follows
%      from it.  The referenced-only path is unchanged by it.
%
%   Lin et al. (2010) print the closeness measure as e(y,r) = E{y*r}, which
%   taken literally also reverses the pull; that one is treated as a slip
%   and the mean square error of Lin et al. (2007) is used instead, as
%   described above.
%
%   EXAMPLE
%
%       [S, H, info] = palm_icaref(X, R);
%       disp([info.corrSR info.corrSreg])   % close to R?  distinct from
%                                           % plain regression?
%
%   See also SVD, EIG.

% ------------------------------------------------------------------ parse

opt = struct( ...
    'nPCA',          [],         ...
    'TargetCorr',    0.995,      ...
    'Xi',            [],         ...
    'XiSchedule',    'relax',    ...
    'XiFactor',      100,        ...
    'Gamma',         1,          ...
    'SignInvariant', true,       ...
    'RhoTol',        2,          ...
    'nIC',           [],         ...
    'Restarts',      1,          ...
    'Init',          'reference',...
    'MaxIter',       1000,       ...
    'StageIter',     100,        ...
    'Tol',           1e-6,       ...
    'Verbose',       false);

if mod(numel(varargin), 2) ~= 0
    error('icaref:badOptions', 'Options must be given as name-value pairs.');
end
names = fieldnames(opt);
for i = 1:2:numel(varargin)
    if ~ischar(varargin{i})
        error('icaref:badOptions', 'Option %d is not a name.', (i+1)/2);
    end
    j = find(strcmpi(varargin{i}, names), 1);
    if isempty(j)
        error('icaref:unknownOption', 'Unknown option ''%s''.', varargin{i});
    end
    opt.(names{j}) = varargin{i+1};
end

% --------------------------------------------------------------- validate

if ~isnumeric(X) || ndims(X) ~= 2 || ~isreal(X) %#ok<ISMAT>
    error('icaref:badX', 'X must be a real 2-D matrix.');
end
if ~isnumeric(R) || ndims(R) ~= 2 || ~isreal(R) %#ok<ISMAT>
    error('icaref:badR', 'R must be a real 2-D matrix, or [].');
end
X = double(X);
[m, T] = size(X);
if isempty(R)
    R = zeros(0, T);          % no references: every unit is free
end
R = double(R);
[l0, Tr] = size(R);

if l0 > 0 && Tr ~= T
    error('icaref:sizeMismatch', ...
        ['R has %d columns but X has %d.  R must lie on the same sample ' ...
         'grid as the columns of X (X holds one feature per row).  If R ' ...
         'has length %d it may be indexed by feature, in which case pass ' ...
         'the transposes.'], Tr, T, m);
end
if T < 2
    error('icaref:tooFewSamples', 'X must have at least two columns.');
end
if ~all(isfinite(X(:)))
    error('icaref:nonFiniteX', 'X contains NaN or Inf.');
end
if ~all(isfinite(R(:)))
    error('icaref:nonFiniteR', 'R contains NaN or Inf.');
end
if m > T
    warning('icaref:wideData', ...
        ['X has more features (%d) than samples (%d), so the whitening ' ...
         'rank is at most %d.'], m, T, min(m, T) - 1);
end

% ------------------------------------------------- centre and normalise R

xbar = mean(X, 2);
Xc   = X - xbar;

if l0 > 0
    Rc  = R - mean(R, 2);
    rsd = sqrt(mean(Rc.^2, 2));
    if any(rsd <= 0)
        error('icaref:constantReference', ...
            ['Reference row(s) %s are constant.  A reference carries no ' ...
             'information this way; to request an unconstrained component ' ...
             'use the nIC option instead.'], mat2str(find(rsd <= 0)'));
    end
    Rn = Rc ./ rsd;
else
    Rn = zeros(0, T);
end

if l0 > 1
    Crr = (Rn*Rn')/T;
    offd = abs(Crr - diag(diag(Crr)));
    if max(offd(:)) > 0.5
        warning('icaref:correlatedReferences', ...
            ['References are mutually correlated (max |r| = %.2f).  Lu & ' ...
             'Rajapakse (2006) note that correlated references should be ' ...
             'orthogonalised before use; that choice is left to you.'], ...
            max(offd(:)));
    end
end

% ------------------------------------------------------ centre and whiten

C = (Xc*Xc')/T;
C = (C + C')/2;
[Evec, Eval] = eig(C);
dval = diag(Eval);
[dval, order] = sort(dval, 'descend');
Evec = Evec(:, order);

keep = dval > max(size(C))*eps(max(dval));
dval = dval(keep);
Evec = Evec(:, keep);
if isempty(dval)
    error('icaref:rankZero', 'X has no variance.');
end
cumvar = cumsum(dval)/sum(dval);

if isempty(opt.nPCA)
    k = find(cumvar >= 0.999, 1, 'first');
    if isempty(k), k = numel(dval); end
elseif ischar(opt.nPCA)
    % 'full' keeps every direction of non-zero variance.  The whitening is
    % then a change of basis and nothing else: no variance is discarded,
    % and the result is the same estimator as the unwhitened formulation of
    % Lu & Rajapakse (2006), whose update carries inv(Cxx) explicitly.
    % Writing V for a square whitening matrix, V*Cxx*V' = I gives
    % inv(Cxx) = V'*V, which is the identity that makes the two equivalent.
    if any(strcmpi(opt.nPCA, {'full', 'max', 'all'}))
        k = numel(dval);
    else
        error('icaref:badnPCA', ...
            'nPCA must be an integer or ''full''.');
    end
else
    k = opt.nPCA;
    if ~isscalar(k) || k ~= fix(k) || k < 1 || k > numel(dval)
        error('icaref:badnPCA', ...
            'nPCA must be an integer between 1 and %d (the rank of X), or ''full''.', ...
            numel(dval));
    end
end
if k < l0
    error('icaref:tooFewDimensions', ...
        ['The PCA step kept %d dimensions but %d references were given.  ' ...
         'Raise nPCA (the rank of X is %d) or supply fewer references.'], ...
        k, l0, numel(dval));
end

% How many components in all.  With references and no nIC this is one per
% reference, which is the behaviour of every earlier version; with no
% references it defaults to the whitened dimension, a complete decomposition.
if isempty(opt.nIC)
    if l0 > 0, l = l0; else, l = k; end
else
    l = opt.nIC;
    if ~isscalar(l) || l ~= fix(l) || l < 1
        error('icaref:badnIC', 'nIC must be a positive integer.');
    end
    if l < l0
        error('icaref:badnIC', ...
            ['nIC is %d but %d references were given.  nIC counts ALL ' ...
             'components, so it cannot be smaller than the number of ' ...
             'references.'], l, l0);
    end
    if l > k
        error('icaref:badnIC', ...
            ['nIC is %d but only %d dimensions were kept.  Raise nPCA ' ...
             '(the rank of X is %d) or ask for fewer components.'], ...
            l, k, numel(dval));
    end
end
lFree = l - l0;
if ~isscalar(opt.Restarts) || opt.Restarts ~= fix(opt.Restarts) || opt.Restarts < 1
    error('icaref:badRestarts', 'Restarts must be a positive integer.');
end

dk = dval(1:k);
Ek = Evec(:, 1:k);
V  = diag(1./sqrt(dk))*Ek';       % k-by-m, whitening
Xw = V*Xc;                        % k-by-T, with Xw*Xw'/T = I

% ------------------------------------------------------------- initialise

switch lower(opt.Init)
    case 'reference'
        W = (Rn*Xw')/T;
    case 'random'
        W = randn(l0, k);
    otherwise
        error('icaref:badInit', 'Init must be ''reference'' or ''random''.');
end
if l0 > 0
    wnorm = sqrt(sum(W.^2, 2));
    dead  = ~isfinite(wnorm) | wnorm < eps;
    if any(dead)
        W(dead, :) = randn(sum(dead), k);
        wnorm = sqrt(sum(W.^2, 2));
    end
    W = symdecorr(W ./ wnorm);
end

% ------------------------------------------------------- the xi schedule

if ~isempty(opt.Xi)
    xi0 = opt.Xi;
    if ~isscalar(xi0) || ~isfinite(xi0) || xi0 <= 0
        error('icaref:badXi', 'Xi must be a positive finite scalar.');
    end
else
    rho0 = opt.TargetCorr;
    if ~isscalar(rho0) || ~(rho0 > 0 && rho0 < 1)
        error('icaref:badTargetCorr', ...
            'TargetCorr must be a scalar strictly between 0 and 1.');
    end
    xi0 = 2 - 2*rho0;
end
if xi0 >= 2
    warning('icaref:looseXi', ...
        ['The initial xi is %.3g.  A xi of 2 or more is satisfied by a ' ...
         'zero correlation with the reference, so the constraint can ' ...
         'never bind and this is blind ICA with a warm start.'], xi0);
end

switch lower(opt.XiSchedule)
    case 'fixed'
        xiList = xi0;
    case 'relax'
        if ~isscalar(opt.XiFactor) || opt.XiFactor <= 1
            error('icaref:badXiFactor', 'XiFactor must be greater than 1.');
        end
        xiList = xi0;
        while numel(xiList) < 10
            next = xiList(end)*opt.XiFactor;
            if next >= 2
                break    % at xi >= 2 the constraint can no longer bind
            end
            xiList(end+1) = next; %#ok<AGROW>
        end
    otherwise
        error('icaref:badXiSchedule', ...
            'XiSchedule must be ''relax'' or ''fixed''.');
end
nStage = numel(xiList);

% ------------------------------------------------------------- main loop
%
% Both blocks below run the SAME update, icastep, with the same cost
% function and the same nonlinearity.  A unit with a reference carries a
% multiplier mu_i; a unit without one has that term absent, which is a
% value and not a branch.  The two blocks are staged rather than solved
% jointly so that the referenced units, which are the better determined
% ones, cannot be perturbed by the free units, which are not.  A
% consequence worth knowing is that the referenced result does not depend
% on nIC at all, and reduces exactly to earlier versions when lFree = 0.

EGv = 1/sqrt(2);                 % E{exp(-v^2/2)} for v ~ N(0,1)
mu  = zeros(l0, 1);
totalIters = 0;
stages = struct('xi', cell(nStage,1), 'iters', [], 'converged', [], ...
                'corrSR', [], 'negentropy', [], 'mu', [], 'rhoGated', []);
gated = false(l0, 1);
converged = true;

% ---- block A: the referenced units, over the xi schedule ----------------

for st = 1:nStage

    if l0 == 0
        stages(st).xi = xiList(st);
        stages(st).iters = 0;
        stages(st).converged = true;
        continue
    end

    xi  = xiList(st);
    cap = opt.StageIter;
    if st == nStage
        cap = opt.MaxIter;       % the relaxed stage gets the iterations
    end
    converged = false;
    it = 0;

    for it = 1:cap
        [W, mu, rho, delta] = icastep(W, zeros(0, k), Xw, Rn, mu, xi, ...
                                      opt.Gamma, opt.SignInvariant, ...
                                      opt.RhoTol, EGv, T);
        gated = (rho == 0);
        if delta < opt.Tol
            converged = true;
            break
        end
    end

    totalIters = totalIters + it;

    Y  = W*Xw;
    cc = mean(Y.*Rn, 2);
    stages(st).xi         = xi;
    stages(st).iters      = it;
    stages(st).converged  = converged;
    stages(st).corrSR     = cc;
    stages(st).negentropy = (mean(exp(-Y.^2/2), 2) - EGv).^2;
    stages(st).rhoGated   = gated;
    stages(st).mu         = mu;

    if opt.Verbose
        if converged, status = 'converged'; else, status = 'capped   '; end
        fprintf(['icaref: stage %d/%d  xi = %-9.4g  iters = %-5d  %s  ' ...
                 'max|corr(S,R)| = %.4f  max mu = %.3g\n'], ...
                st, nStage, xi, it, status, max(abs(cc)), max(mu));
    end
end

% ---- block B: the free units, in the complement of block A --------------
%
% The referenced rows are frozen here, so restarts perturb only the free
% units and the referenced answer is identical across them.  Restarts are
% kept because the unconstrained iteration can stall with two units at
% forty-five degrees between a pair of sources, which info.converged does
% not reliably detect; the restart attaining the greatest total negentropy
% is kept.

Wfree       = zeros(0, k);
freeIters   = 0;
freeConv    = true;
freeGated   = false(0, 1);
rhoFree     = zeros(0, 1);
restartNeg  = zeros(opt.Restarts, 1);

if lFree > 0
    bestNeg = -Inf;
    for rs = 1:opt.Restarts
        Wf = randn(lFree, k);
        Wf = orthoblock(Wf, W);
        cv = false;
        itf = 0;
        for itf = 1:opt.MaxIter
            [Wf, ~, rhoF, delta] = icastep(Wf, W, Xw, zeros(0, T), ...
                                           zeros(0, 1), [], opt.Gamma, ...
                                           false, opt.RhoTol, EGv, T);
            if delta < opt.Tol
                cv = true;
                break
            end
        end
        neg = sum(rhoF.^2);
        restartNeg(rs) = neg;
        if neg > bestNeg
            bestNeg   = neg;
            Wfree     = Wf;
            freeConv  = cv;
            freeIters = itf;
            rhoFree   = rhoF;
            freeGated = (rhoF == 0);
        end
        if opt.Verbose
            fprintf(['icaref: free restart %d/%d  iters = %-5d  %s  ' ...
                     'total negentropy = %.4g\n'], rs, opt.Restarts, itf, ...
                    char(cv*'converged' + (~cv)*'capped   '), neg);
        end
    end
    totalIters = totalIters + freeIters;
    converged  = converged && freeConv;
end

% ---------------------------------------------------------------- outputs

% Referenced units keep the order of R and are signed to their reference.
% Free units follow, ordered by negentropy, and are signed by a convention:
% the sample of largest magnitude is made positive, which is deterministic
% and does not depend on a noisy statistic.

if lFree > 0
    [~, ord] = sort(rhoFree.^2, 'descend');
    Wfree     = Wfree(ord, :);
    rhoFree   = rhoFree(ord);
    freeGated = freeGated(ord);
end
Wall = [W; Wfree];
Yall = Wall*Xw;

sg = ones(l, 1);
if l0 > 0
    cc          = mean(Yall(1:l0, :).*Rn, 2);
    sg(1:l0)    = sign(cc);
    sg(sg == 0) = 1;
end
if lFree > 0
    Yf = Yall(l0+1:end, :);
    [~, pk] = max(abs(Yf), [], 2);
    pks = Yf(sub2ind(size(Yf), (1:lFree)', pk));
    sf  = sign(pks);
    sf(sf == 0) = 1;
    sg(l0+1:end) = sf;
end
S = sg .* Yall;

isFree = [false(l0, 1); true(lFree, 1)];

% second-order (MMSE) baseline, the thing ICA-R must beat to be worth
% running.  It is defined only where there is a reference to regress on.
Sreg     = NaN(l, T);
corrSreg = NaN(l, 1);
corrSR   = NaN(l, 1);
if l0 > 0
    Wreg  = (Rn*Xw')/T;
    rn    = sqrt(sum(Wreg.^2, 2));
    rn(rn < eps) = 1;
    Sr    = (Wreg ./ rn)*Xw;
    rsd2  = sqrt(mean(Sr.^2, 2));
    rsd2(rsd2 < eps) = 1;
    Sr    = Sr ./ rsd2;
    Sreg(1:l0, :)  = Sr;
    corrSreg(1:l0) = mean(S(1:l0, :).*Sr, 2);
    corrSR(1:l0)   = sg(1:l0) .* cc;
end

% mixing matrix by least squares: X ~ H*S + xbar
H = (Xc*S')/(S*S');

if nargout > 2
    Gall = exp(-S.^2/2);
    info             = struct();
    info.corrSR      = corrSR;
    info.corrSreg    = corrSreg;
    info.Sreg        = Sreg;
    info.free        = isFree;
    info.negentropy  = (mean(Gall, 2) - EGv).^2;
    info.gaussian    = [gated; freeGated];
    info.kurtosis    = mean(S.^4, 2) - 3;
    info.mu          = mu;
    info.stages      = stages;
    info.converged   = converged;
    info.iters       = totalIters;
    info.freeIters   = freeIters;
    info.restartNegentropy = restartNeg;
    info.W           = (sg .* Wall)*V;
    info.V           = V;
    info.nPCA        = k;
    info.nIC         = l;
    info.varRetained = cumvar(k);
    info.gamma       = opt.Gamma;
    info.xiStages    = xiList;
end

end

% ---------------------------------------------------------------- helpers

function [Wn, mu, rho, delta] = icastep(W, Wfrozen, Xw, Rn, mu, xi, ...
                                        gamma, signInv, rhoTol, EGv, T)
%ICASTEP  One fixed-point update, shared by referenced and free units.
%   Rn empty means the unit has no reference: the closeness term is then
%   absent and mu plays no part.  Wfrozen, if non-empty, holds rows this
%   block must stay orthogonal to.

Y = W*Xw;

if isempty(Rn)
    Reff = [];
else
    if signInv
        sg = sign(mean(Y.*Rn, 2));
        sg(sg == 0) = 1;
        Reff = sg .* Rn;
    else
        Reff = Rn;
    end
    closeness = mean((Y - Reff).^2, 2);          % = 2 - 2*corr(y,r)
    mu = max(0, mu + gamma*(closeness - xi));
end

Gy    = exp(-Y.^2/2);
rho   = mean(Gy, 2) - EGv;
rhoSE = sqrt(max(mean(Gy.^2, 2) - mean(Gy, 2).^2, 0)/T);
rho(abs(rho) < rhoTol*rhoSE) = 0;

Wn = rho .* ((-Y.*Gy)*Xw'/T - mean((Y.^2 - 1).*Gy, 2) .* W);
if ~isempty(Reff)
    Wn = Wn + mu .* (Reff*Xw'/T);
end

wnorm = sqrt(sum(Wn.^2, 2));
dead  = ~isfinite(wnorm) | wnorm < 1e-12;
if any(dead)
    Wn(dead, :) = W(dead, :);
    wnorm(dead) = 1;
end
Wn = Wn ./ wnorm;

if isempty(Wfrozen)
    Wn = symdecorr(Wn);
else
    Wn = orthoblock(Wn, Wfrozen);
end

flip = sign(sum(Wn.*W, 2));
flip(flip == 0) = 1;
Wn = flip .* Wn;

delta = 1 - min(sum(Wn.*W, 2));
end

function Wn = orthoblock(Wn, Wfrozen)
%ORTHOBLOCK  Project rows out of the span of Wfrozen, renormalise, then
%   decorrelate them among themselves.  Wfrozen has orthonormal rows.
if ~isempty(Wfrozen)
    Wn = Wn - (Wn*Wfrozen')*Wfrozen;
end
wnorm = sqrt(sum(Wn.^2, 2));
bad   = ~isfinite(wnorm) | wnorm < 1e-12;
if any(bad)
    Wn(bad, :) = randn(sum(bad), size(Wn, 2));
    if ~isempty(Wfrozen)
        Wn(bad, :) = Wn(bad, :) - (Wn(bad, :)*Wfrozen')*Wfrozen;
    end
    wnorm = sqrt(sum(Wn.^2, 2));
end
Wn = symdecorr(Wn ./ wnorm);
end

function W = symdecorr(W)
%SYMDECORR  W <- (W*W')^(-1/2)*W, by eigendecomposition so that it also
%   runs where SQRTM is unavailable.
A = W*W';
A = (A + A')/2;
[E, D] = eig(A);
d = max(diag(D), eps);
W = E*diag(1./sqrt(d))*E'*W;
end
