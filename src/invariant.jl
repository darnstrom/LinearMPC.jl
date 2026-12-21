function invariant_set(F::Matrix{<:Real},xmin=zeros(0),xmax=zeros(0);
              wmin=zeros(0),wmax=zeros(0),
              G=zeros(0),umin=zeros(0),umax=zeros(0),
              Ax=zeros(0),bx=zeros(0),
              Agu=zeros(0,0),Agx=zeros(0,0),bg=zeros(0),
              max_iter=500, eps_shrink=1e-3)

    # Setup the sets X = {x : H'*x ≤ h }, and {(x,u) : Hgx'*x + Hgu'*u ≤ hg}
    nx,nu = size(F,1),isempty(G) ? 0 : size(G,2)
    H,h = zeros(nx,0),zeros(0)
    if(!isempty(xmax))
        H,h = [I(nx) -I(nx)], [xmax;-xmin]
    end
    if(!isempty(Ax))
        H,h = [H Ax'], [h;bx]
    end

    Hgx,Hgu,hg = zeros(nx,0),zeros(nu,0),zeros(0)
    if(nu > 0 && !isempty(umax))
        Hgx,Hgu,hg = zeros(nx,2*nu),[I(nu) -I(nu)],[umax;-umin]
    end
    if(!isempty(Agu))
        Hgx = [Hgx (isempty(Agx) ? zeros(nx,size(Agu,1)) : Agx')]
        Hgu,hg = [Hgu Agu'],[hg;bg]
    end

    H,h = Matrix{Float64}(H),Vector{Float64}(h)
    FG = nu > 0 ? [F G] : F
    # Pk[l] contains constraints for the preimage after l-1 inputs have been eliminated.
    # These are kept between iterations, so only combinations that include at least one new
    # constraint have to be formed: all other combinations have already been considered.
    # (With many inputs, the number of combinations is too large => use eliminate instead)
    incremental = nu <= 2
    Pk = [(zeros(nx+nu-l+1,0),zeros(0)) for l in 1:nu]
    new = 1:length(h) # Constraints that were added in the previous iteration

    for iter in 1:max_iter
        # Constraints for the preimage
        ids = incremental ? new : 1:length(h)
        Hadd,hadd = FG'*H[:,ids],h[ids]
        if(!isempty(wmax))
            # compute hi - max_{w∈W} hi'*w (where W is a box => explicit solution)
            for (i,hi) in enumerate(eachcol(view(H,:,ids)))
                hadd[i] -= sum(hi[j] * ( hi[j] > 0 ? wmax[j] : wmin[j]) for j in 1:nx)
            end
        end
        if(iter == 1 || !incremental)
            Hadd,hadd = [Hadd [Hgx;Hgu]], [hadd;hg]
        end
        Hadd,hadd,feasible = normalized_constraints(Hadd,hadd)

        # Eliminate the inputs, last input first
        if(!incremental)
            feasible = feasible && !isempty(Hadd,hadd)
            Hadd,hadd = feasible ? eliminate(Hadd,hadd,collect(nx+1:nx+nu)) : (zeros(nx,0),zeros(0))
        end
        for l in 1:(incremental ? nu : 0)
            Hl,hl = Pk[l]
            nl = length(hl)
            Hl,hl = [Hl Hadd],[hl;hadd]
            if(!feasible || isempty(Hl,hl))
                feasible = false
                break
            end
            Hl,hl,ids = minrep(Hl,hl;return_ids=true)
            Pk[l] = (Hl,hl)
            Hadd,hadd,ok = combine_last(Hl,hl,count(<=(nl),ids))
            feasible &= ok
        end

        nold  = length(h)
        if(feasible)
            H,h = [H Hadd], [h;hadd]
            isempty(h) && return H,h # No constraints
            feasible = !isempty(H,h)
        end
        if(feasible)
            H,h = minrep(H, h; keep=1:nold, tol_weak=1e-6+1e-5)
            length(h) == nold && return H,h # All new constraints redundant -> terminate
            h[nold+1:end].-=eps_shrink # shrink new constraints
            nnew = length(h)-nold
            H,h = minrep(H, h; keep=nold+1:length(h))
            new = length(h)-nnew+1:length(h)
        end
        if(!feasible || isempty(h))
            @warn "The invariant set is empty"
            return [Matrix(1.0I,nx,1) -Matrix(1.0I,nx,1)],[-1.0,-1.0] # x1 ≤ -1, x1 ≥ 1
        end
    end
    @warn "Maximum number of iterations reached, the set might not be invariant"
    return H,h
end

# Normalize constraints and remove trivial ones. The last output is false if infeasible
function normalized_constraints(A,b;tol=1e-10)
    norms = [norm(a) for a in eachcol(A)]
    ids = findall(>(tol),norms)
    feasible = all(b[i] >= -tol for i in 1:length(b) if norms[i] <= tol)
    return A[:,ids]./norms[ids]',b[ids]./norms[ids],feasible
end

# Eliminate the last variable by combining constraints with opposite signs. Only
# combinations with at least one constraint that is new (index > nold) are considered.
function combine_last(A,b,nold;tol=1e-11)
    n = size(A,1)
    a = A[n,:]
    I0 = [i for i in nold+1:length(b) if abs(a[i]) <= tol]
    pairs = [(i,j) for i in findall(>(tol),a) for j in findall(<(-tol),a) if max(i,j) > nold]
    C,d = zeros(n-1,length(I0)+length(pairs)),zeros(length(I0)+length(pairs))
    C[:,1:length(I0)] = A[1:n-1,I0]
    d[1:length(I0)] = b[I0]
    for (k,(i,j)) in enumerate(pairs)
        k += length(I0)
        for r in 1:n-1
            C[r,k] = a[i]*A[r,j]-a[j]*A[r,i]
        end
        d[k] = a[i]*b[j]-a[j]*b[i]
    end
    return normalized_constraints(C,d)
end
