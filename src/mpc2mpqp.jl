struct DenseObjective
    H::Matrix{Float64}
    f::Vector{Float64}
    f_theta::Matrix{Float64}
    H_theta::Matrix{Float64}
    Hsqrt::Union{Nothing,Matrix{Float64}} # H = Hsqrt'*Hsqrt (nothing if not formed)
end
DenseObjective(H,f,f_theta,H_theta) = DenseObjective(H,f,f_theta,H_theta,nothing)

struct DenseConstraints
    A::Matrix{Float64}
    bu::Vector{Float64}
    bl::Vector{Float64}
    W::Matrix{Float64}
    issoft::BitVector
    isbinary::BitVector
    prio::Vector{Cint}
end

# Create Φ and Γ such that 
# X = Φ x0 + Γ U  (where X and U contains xi and ui stacked..)
function state_predictor(F,G,Np,Nc)
    nx,nu = size(G);
    Γ = zeros((Np+1)*nx,Nc*nu);
    Φ = zeros((Np+1)*nx,nx);
    Φ[1:nx,:] = I(nx);

    Gtot = G; 
    Ftot = F;
    for i in 1:Nc 
        for j in 0:(Nc-i)
            Γ[((i+j)*nx+1):(i+j+1)*nx,(j*nu+1):(j+1)*nu] = Gtot; 
        end
        Φ[i*nx+1:(i+1)*nx,:] = Ftot;
        i == Nc && break

        Ftot*=F;
        Gtot=F*Gtot
    end
    # Set ui = u_Nc for i>Nc 
    for i in Nc+1:Np
        Γ[(nx*i+1):nx*(i+1),:] .= F*Γ[(nx*(i-1)+1):nx*i,:];
        Γ[(nx*i+1):nx*(i+1),end-nu+1:end] +=G;

        Φ[i*nx+1:(i+1)*nx,:] = F*Φ[nx*(i-1)+1:nx*i,:]
    end
    return Φ::Matrix{Float64},Γ::Matrix{Float64}
end

function disturbance_predictor(F,E,Np)
    nx,nd = size(E)
    Ψ = zeros((Np+1)*nx, Np*nd)
    for k in 1:Np
        rows = k*nx+1:(k+1)*nx
        prev = (k-1)*nx+1:k*nx
        Ψ[rows, :] .= F*Ψ[prev, :]
        Ψ[rows, (k-1)*nd+1:k*nd] .+= E
    end
    return Ψ::Matrix{Float64}
end

function disturbance_preview_predictor(mpc::MPC, F)
    nd = mpc.model.nd
    nxe = size(F,1)
    nd == 0 && return zeros((mpc.Np+1)*nxe, 0)
    E = [mpc.model.Gd; zeros(nxe-mpc.model.nx, nd)]
    return disturbance_predictor(F, E, mpc.Np)
end

take_cols(W, start, len) = len == 0 ? zeros(size(W,1), 0) : W[:, start:start+len-1]

function insert_preview_parameter_blocks(mpc::MPC, W, Wr, Wd)
    nx = mpc.model.nx
    nr_base = mpc.settings.reference_preview ? 0 : mpc.nr
    nd_base = mpc.settings.disturbance_preview ? 0 : mpc.nd

    idx = nx + nr_base + nd_base
    parts = Matrix{Float64}[take_cols(W, 1, nx)]

    if mpc.settings.reference_preview && !isempty(Wr)
        push!(parts, Wr)
    else
        push!(parts, take_cols(W, nx+1, nr_base))
    end

    if mpc.settings.disturbance_preview && !isempty(Wd)
        push!(parts, Wd)
    else
        push!(parts, take_cols(W, nx+nr_base+1, nd_base))
    end

    push!(parts, take_cols(W, idx+1, size(W,2)-idx))
    return hcat(parts...)
end

function disturbance_preview_direct(A, ks, Np, nd)
    m = size(A,1)
    W = zeros(m*length(ks), nd*Np)
    (isempty(A) || nd == 0) && return W

    for (i,k) in enumerate(ks)
        if 2 <= k <= Np+1
            rows = (i-1)*m+1:i*m
            cols = (k-2)*nd+1:(k-1)*nd
            W[rows, cols] .= -A
        end
    end
    return W
end

function stage_preview_direct(A, ks, Np, np)
    m = size(A,1)
    W = zeros(m*length(ks), np*Np)
    (isempty(A) || np == 0) && return W

    for (i,k) in enumerate(ks)
        if 1 <= k <= Np+1
            rows = (i-1)*m+1:i*m
            col_id = min(k, Np)
            cols = (col_id-1)*np+1:col_id*np
            W[rows, cols] .= -A
        end
    end
    return W
end

function parameter_preview_direct(mpc::MPC, A, ks, Np, np)
    m = size(A,1)
    W = zeros(m*length(ks), mpc.settings.parameter_preview ? np*Np : np)
    (isempty(A) || np == 0) && return W

    for (i,k) in enumerate(ks)
        if 1 <= k <= Np+1
            rows = (i-1)*m+1:i*m
            if mpc.settings.parameter_preview
                col_id = min(k, Np)
                cols = (col_id-1)*np+1:col_id*np
            else
                cols = 1:np
            end
            W[rows, cols] .= -A
        end
    end
    return W
end

stage_parameter_matrix(mpc::MPC, A, N) = mpc.settings.parameter_preview ? kron(Matrix{Float64}(I, N, N), A) : repeat(A, N, 1)

function get_parameter_dims(mpc::MPC)
    # Use stored values if QP is set up, otherwise compute from settings
    # This ensures consistency between the QP and parameter vector at runtime
    if mpc.mpqp_issetup
        return mpc.model.nx, mpc.nr, mpc.nd, mpc.nuprev, mpc.np
    end
    nr = mpc.settings.reference_tracking ?  mpc.model.ny : 0
    if mpc.settings.reference_preview && !mpc.settings.reference_condensation && nr > 0
        nr = nr * mpc.Np  # Reference preview uses Np time steps
    end
    nd = mpc.model.nd
    if mpc.settings.disturbance_preview && nd > 0
        nd = nd * mpc.Np
    end
    nuprev = !iszero(mpc.weights.Rr) || any(!iszero(c.Aup) for c in mpc.constraints) ? mpc.model.nu : 0
    np = get_affine_parameter_base_dim(mpc) * (mpc.settings.parameter_preview ? mpc.Np : 1)
    return mpc.model.nx,nr,nd,nuprev,np
end

function get_parameter_names(mpc::Union{MPC,ExplicitMPC})
    nx,nr,nd,nuprev,np = get_parameter_dims(mpc)
    names = copy(mpc.model.labels.x)
    if nr > 0
        if mpc.settings.reference_preview && !mpc.settings.reference_condensation
            # For reference preview, create names for each time step
            for k in 0:mpc.Np-1
                push!(names, Symbol.(string.(mpc.model.labels.y).*"r_$k")...)
            end
        else
            push!(names,Symbol.(string.(mpc.model.labels.y).*"r")...)
        end
    end
    if nd > 0
        if mpc.settings.disturbance_preview
            for k in 0:mpc.Np-1
                push!(names, Symbol.(string.(mpc.model.labels.d).*"_$k")...)
            end
        else
            push!(names,mpc.model.labels.d...)
        end
    end
    nuprev>0 && push!(names,Symbol.(string.(mpc.model.labels.u).*"p")...)
    if np > 0
        np_base = get_affine_parameter_base_dim(mpc)
        if mpc.settings.parameter_preview
            for k in 0:mpc.Np-1, i in 1:np_base
                push!(names, Symbol("p$(i)_$k"))
            end
        else
            for i in 1:np_base
                push!(names, Symbol("p$i"))
            end
        end
    end
    return names
end

# Create A u <= b+W*theta
# correspoding to  lb<=u_i<=ub for i ∈ {1,2,...,Nc}
function create_controlbounds(mpc::MPC, F, Γ, Φ)
    nu,nx,Nb = mpc.model.nu, mpc.model.nx, mpc.Nc
    _,_,_,_,np = get_parameter_dims(mpc)
    nxe = sum(get_parameter_dims(mpc))-np
    mpc.settings.reference_preview && (nxe-=mpc.nr) # reference not part of extended state
    mpc.settings.disturbance_preview && (nxe-=mpc.nd) # disturbance not part of extended state
    !iszero(mpc.model.f_offset) && (nxe+=1); # constant offset in dynamics

    #-K*X + V = -K*(Γ V + Φ x0) + V 
    #         = (I-K*Γ)V -K Φ x0
    Kfull = kron(I(Nb),[mpc.K zeros(nu,nxe-nx)])
    if(!iszero(mpc.K))
        A = (I-Kfull*Γ[1:Nb*nxe, 1:Nb*nu])
        W = Kfull*Φ[1:Nb*nxe,:]
    else
        A = zeros(0,mpc.Nc*nu)
        W = zeros(Nb*nu,nxe)
    end
    # Create bounds
    ub = repeat(mpc.umax,Nb,1)
    lb = repeat(mpc.umin,Nb,1)

    # Tighten constraint
    if(!iszero(mpc.K) && (!iszero(mpc.model.wmin) || !iszero(mpc.model.wmax)))
        FK= mpc.model.F-mpc.model.G*mpc.K
        ut,lt= constraint_tightening(-mpc.K,FK,1:Nb,mpc.model.wmin,mpc.model.wmax,mpc.Δx0)
        ub -= ut
        lb += lt
    end

    Wr = mpc.settings.reference_preview ? zeros(size(W,1), mpc.nr) : zeros(size(W,1), 0)
    Wd = if mpc.settings.disturbance_preview
        Kfull*disturbance_preview_predictor(mpc, F)[1:Nb*nxe, :]
    else
        zeros(size(W,1), 0)
    end
    W = insert_preview_parameter_blocks(mpc, W, Wr, Wd)
    np > 0 && (W = [W zeros(size(W,1), np)])
    return A,ub,lb, W
end

# Create A u <= b+W*theta
# correspoding to lb <= Au*uk+ Ax*xk <=ub for k ∈ ks
function create_general_constraints(mpc::MPC,F,Γ,Φ)
    # extract data
    Np, Nc= mpc.Np, mpc.Nc
    m= length(mpc.constraints)
    nu,nx = mpc.model.nu, mpc.model.nx
    _,_,_,_,np = get_parameter_dims(mpc)

    nxe = sum(get_parameter_dims(mpc))-np
    if mpc.settings.reference_preview
        nxe-=mpc.nr # reference not part of extended state
        nrx = 0
    else
        nrx = mpc.nr
    end
    if mpc.settings.disturbance_preview
        nxe-=mpc.nd # disturbance not part of extended state
        ndx = 0
    else
        ndx = mpc.nd
    end
    !iszero(mpc.model.f_offset) && (nxe+=1); # constant offset in dynamics

    ubtot,lbtot = zeros(0,1),zeros(0,1);
    Axtot,Autot = zeros(0,nxe*(Np+1)), zeros(0,nu*Nc);
    issoft,isbinary = falses(0),falses(0)
    prios = zeros(Int,0)
    Wd_direct = zeros(0, mpc.settings.disturbance_preview ? mpc.nd : 0)
    Wp_direct = zeros(0, np)

    eyeX, eyeU = I(Np+1), I(Nc);
    eyeU = [eyeU;zeros(Bool,1+Np-Nc,Nc)] # Zeros address that Nc < Np (terminal state)

    tighten_constraints = !iszero(mpc.model.wmin) || !iszero(mpc.model.wmax) || !iszero(mpc.Δx0)

    for c in mpc.constraints 
        mi = size(c.Au,1);
        kmax = iszero(c.Au) ? Np+1 : Np
        ks = [k for k in c.ks if k<= kmax]
        Ni = length(ks);

        Ax = c.Ax-c.Au*mpc.K
        Ar = isempty(c.Ar) || nrx == 0 ? zeros(mi,nrx) : c.Ar
        Ad = isempty(c.Ad) || ndx == 0 ? zeros(mi,ndx) : c.Ad
        Aup = isempty(c.Aup) ? zeros(mi,mpc.nuprev) : c.Aup
        Ah = iszero(mpc.model.f_offset) ? zeros(mi,0) : zeros(mi,1)

        Autot = [Autot; kron(eyeU[ks,:],c.Au)]
        Axtot = [Axtot; kron(eyeX[ks,:],[Ax Ar Ad Aup Ah])]

        ubi = repeat(c.ub,Ni,1)
        lbi = repeat(c.lb,Ni,1)
        if(tighten_constraints)
            FK = mpc.model.F-mpc.model.G*mpc.K
            ut,lt= constraint_tightening(Ax,FK,ks,mpc.model.wmin,mpc.model.wmax,mpc.Δx0)
            ubi -= ut
            lbi += lt
        end
        ubtot = [ubtot;ubi]
        lbtot = [lbtot;lbi]

        issoft = [issoft;repeat([c.soft],mi*Ni)]
        isbinary = [isbinary;repeat([c.binary],mi*Ni)]
        prios = [prios;repeat([c.prio],mi*Ni)]
        mpc.settings.disturbance_preview && (Wd_direct = [Wd_direct; disturbance_preview_direct(isempty(c.Ad) ? zeros(mi, mpc.model.nd) : c.Ad, ks, Np, mpc.model.nd)])
        if np > 0
            np_base = get_affine_parameter_base_dim(mpc)
            Wp_direct = [Wp_direct; parameter_preview_direct(mpc, isempty(c.Ap) ? zeros(mi, np_base) : c.Ap, ks, Np, np_base)]
        end
    end
    A=Axtot*Γ+Autot;
    W = -Axtot*Φ;

    # Add extra row due to reference preview
    Wr = zeros(size(W,1), 0)
    if mpc.settings.reference_tracking && mpc.settings.reference_preview
        # The rows are those of the time steps kept above. Column block j of the preview is the
        # reference at x_j, which is the state at time step k = j+1; the first block is also used at k = 1.
        ny = mpc.model.ny
        Wr = zeros(0,mpc.nr)
        for c in mpc.constraints
            mi = size(c.Au,1)
            kmax = iszero(c.Au) ? Np+1 : Np
            ks = [k for k in c.ks if k<= kmax]
            Ar = isempty(c.Ar) ? zeros(mi,ny) : c.Ar
            if mpc.settings.reference_condensation
                Wrn = repeat(-Ar,length(ks))
            else
                Wrn = zeros(mi*length(ks),mpc.nr)
                for (i,k) in enumerate(ks)
                    j = max(k-1,1)
                    Wrn[(i-1)*mi+1:i*mi,(j-1)*ny+1:j*ny] .= -Ar
                end
            end
            Wr = [Wr; Wrn]
        end
    end

    Wd = mpc.settings.disturbance_preview ? -Axtot*disturbance_preview_predictor(mpc, F) + Wd_direct : zeros(size(W,1), 0)
    W = insert_preview_parameter_blocks(mpc, W, Wr, Wd)

    np > 0 && (W = [W Wp_direct])

    return A,ubtot,lbtot,W,issoft,isbinary,prios
end

# Compute A,b,W such that the constraints for a given MPC structure
# are on the form A U<=b W th
function create_constraints(mpc::MPC,F,Φ,Γ)

    n = size(Γ,2);
    nth = sum(get_parameter_dims(mpc))
    !iszero(mpc.model.f_offset) && (nth +=1); # constant offset in dynamics
    # Control bounds
    if(!isempty(mpc.umax))
        A,bu,bl,W = create_controlbounds(mpc,F,Γ,Φ)
        issoft= falses(n);
        prios = zeros(Int,n)
        isbinary = falses(mpc.model.nu*mpc.Nc)
        for (j, id) in enumerate(mpc.binary_controls)
            Nb = mpc.Nc_binary isa AbstractVector ? mpc.Nc_binary[j] : mpc.Nc_binary
            Nb = Nb < 0 ? mpc.Nc : min(Nb, mpc.Nc)
            for k in 1:Nb
                isbinary[(k-1)*mpc.model.nu+id] = true
            end
        end
    else
        A = zeros(0,n);
        bu,bl,W = zeros(0),zeros(0),zeros(0,nth);
        issoft,isbinary = falses(0),falses(0)
        prios = zeros(0)
    end

    # General constraints
    if(!isempty(mpc.constraints))
        Ag,bug,blg,Wg,softg,binaryg,priog = create_general_constraints(mpc,F,Γ,Φ);
        my = Int(size(Ag,1));
        prios = [prios;priog]
        issoft = [issoft; softg];
        isbinary = [isbinary; binaryg]
        bu = [bu;bug];
        bl = [bl;blg];
        A = [A;Ag];
        W = [W;Wg];
    end

    # Collapse constant term in constraints. The constant is the last column of the extended state,
    # which precedes the columns of the generalized parameters.
    if(!iszero(mpc.model.f_offset))
        _,_,_,_,np = get_parameter_dims(mpc)
        ic = size(W,2) - np
        bu += W[:,ic]
        bl += W[:,ic]
        W = W[:,1:end .!= ic]
    end

    return DenseConstraints(A,bu[:],bl[:],W,issoft,isbinary,prios)
end

# Create H, f_theta, H_theta such that the objective function for a given
# MPC problem is formulated as 0.5 U' H U+th'F_theta' U + 0.5 th' H_theta th
# (where th contains x0, r and u(k-1))
function create_objective(mpc::MPC,F,Φ,Γ,C,w::MPCWeights,nu::Int,nx::Int)

    Q,R,S,Qf = w.Q, w.R, w.S, w.Qf
    N,Nc = mpc.Np,mpc.Nc
    ny = mpc.model.ny

    Q_full,Qf_full = Q[1:ny,1:ny],Qf[1:ny,1:ny]
    C_full = C[1:ny,:]

    pos_ids_Q = findall(diag(Q).>0); # Ignore zero indices... (and negative)
    Q = Q[pos_ids_Q,pos_ids_Q];
    Cp = C[pos_ids_Q,:];

    pos_ids_Qf = findall(diag(Qf).>0); # Ignore zero indices... (and negative)
    Qf = Qf[pos_ids_Qf,pos_ids_Qf];
    Cf = C[pos_ids_Qf,:];


    # Get parameter dimensions
    nxp, nrp, ndp, nup, npp = get_parameter_dims(mpc)

    # ==== From u' R u ====
    H = kron(I(Nc),R);
    f = zeros(size(H,1),1);
    H[end-nu+1:end,end-nu+1:end] .+= (N-Nc)*R # To accound for Nc < N...

    # Compensate for nonzero operating point: linear term of (u-uo)'Ro(u-uo) with u = v - K x, where Ro is
    # the weight on u only (R also contains the weight Rr of the control increments)
    if(!mpc.settings.reference_tracking && !iszero(mpc.model.uo))
        Ro = mpc.weights.R
        Uo = repeat(mpc.model.uo,Nc)
        HRo = kron(I(Nc),Ro)
        HRo[end-nu+1:end,end-nu+1:end] .+= (N-Nc)*Ro
        f-=HRo*Uo
        if(!iszero(mpc.K) && !iszero(Ro)) # contribution from prestabilizing feedback
            KR = [-mpc.K'*Ro;zeros(nx-size(mpc.K,2),nu)]
            KRtot = [kron(I(Nc),KR);zeros((N-Nc+1)*nx,Nc*nu)]
            KRtot[Nc*nx+1:N*nx,end-nu+1:end] = repeat(KR,N-Nc,1) # Due to control horizon
            f-=Γ'*KRtot*Uo
        end
    end

    # ==== From (Cx)'Q(Cx) ====
    CQCtot  = kron(I(N+1),Cp'*Q*Cp);
    CQCf = Cf'*Qf*Cf
    CQCf[1:nxp,1:nxp] .+= mpc.weights.Qfx
    CQCtot[end-nx+1:end,end-nx+1:end].=CQCf


    H += Γ'*CQCtot*Γ; 
    # f_theta & H_theta for state parameters
    f_theta  = Γ'*CQCtot*Φ; # from x0
    H_theta  = Φ'*CQCtot*Φ
    if(!mpc.settings.reference_tracking && !iszero(mpc.model.xo))
        # Center the model outputs on C xo. The other rows of the extended output (the feedback term
        # K x of u'Ru and the control increments) are not centered.
        yo = zeros(size(C,1))
        yo[1:ny] = C[1:ny,1:nxp]*mpc.model.xo
        xs = Cp'*Q*yo[pos_ids_Q]
        xsf = Cf'*Qf*yo[pos_ids_Qf]
        xsf[1:nxp] .+= mpc.weights.Qfx*mpc.model.xo
        f -= Γ'*[repeat(xs,N);xsf]
    end

    # ==== From x' S u ====
    Stot = zeros((N+1)*nx, Nc*nu)
    if(!iszero(S))
        Stot[1:Nc*nx, :] = kron(I(Nc),S)
        Stot[Nc*nx+1:N*nx,end-nu+1:end] = repeat(S,N-Nc,1) # Due to control horizon
        GS = Γ'*Stot
        H += (GS + GS')
        f_theta += Stot'*Φ
    end

    # ==== Reference tracking terms ====
    if nrp > 0 && mpc.settings.reference_preview
        f_theta,H_theta = ref_preview_cost(mpc,Γ,C_full,Q_full,Qf_full,H,f_theta,H_theta)
    end
    if ndp > 0 && mpc.settings.disturbance_preview
        f_theta,H_theta = disturbance_preview_cost(mpc,F,Γ,CQCtot,C_full,Q_full,Qf_full,f_theta,H_theta)
        if !iszero(S)
            # The S cross term against the disturbance-driven part of the predicted state:
            # x = Φ x0 + Γ U + Ψ D, and the condensation above (Stot'*Φ) covers only the x0
            # part. Without preview the disturbance is folded into the extended state, so Φ
            # already carries it; with preview it is a parameter and needs its own columns.
            dcols = nxp+nrp+1:nxp+nrp+ndp
            f_theta[:,dcols] .+= Stot'*disturbance_preview_predictor(mpc, F)
        end
    end

    # ==== Generalized parameter cost on state and control inputs ====
    np_base = get_affine_parameter_base_dim(mpc)
    Ex = isempty(w.Ex) ? zeros(mpc.model.nx, np_base) : w.Ex
    ex = isempty(w.ex) ? zeros(mpc.model.nx) : w.ex
    Eu = isempty(w.Eu) ? zeros(nu, np_base) : w.Eu
    eu = isempty(w.eu) ? zeros(nu) : w.eu
    size(Ex, 1) == mpc.model.nx || throw(ArgumentError("Affine objective matrix Ex must have $(mpc.model.nx) rows"))
    size(Ex, 2) == np_base || throw(ArgumentError("Affine objective matrix Ex must have $np_base columns"))
    length(ex) == mpc.model.nx || throw(ArgumentError("Affine objective vector ex must have length $(mpc.model.nx)"))
    size(Eu, 1) == nu || throw(ArgumentError("Affine objective matrix Eu must have $nu rows"))
    size(Eu, 2) == np_base || throw(ArgumentError("Affine objective matrix Eu must have $np_base columns"))
    length(eu) == nu || throw(ArgumentError("Affine objective vector eu must have length $nu"))

    # Map from the decision variables to the controls of all N steps (u_{Nc-1} is held after Nc)
    Tu = [Matrix{Float64}(I, Nc, Nc); zeros(N-Nc, Nc)]
    Tu[Nc+1:end, end] .= 1
    Umap = kron(Tu, Matrix{Float64}(I, nu, nu))
    f .+= Umap' * repeat(eu, N)

    x_selector = [Matrix{Float64}(I, mpc.model.nx, mpc.model.nx) zeros(mpc.model.nx, nx-mpc.model.nx)]
    Xmap = kron(Matrix{Float64}(I, N, N), x_selector)
    Γx = Xmap * Γ[nx+1:end, :]
    f .+= Γx' * repeat(ex, N)

    if npp > 0
        Fp = zeros(size(f_theta, 1), npp)
        Fp .+= Umap' * stage_parameter_matrix(mpc, Eu, N)
        Fp .+= Γx' * stage_parameter_matrix(mpc, Ex, N)
        f_theta = [f_theta Fp]

        nth_current = size(H_theta, 1)
        H_theta = [H_theta zeros(nth_current, npp);
                   zeros(npp, nth_current+npp)]
    end

    # Add regularization for binary variables: (u - umin)(u - umax) vanishes at the bounds, so it does not
    # change the solution where the control is binary. It is added only over the binary horizon of each
    # control: where the control is relaxed it would reward values between the bounds.
    fbin = zeros(mpc.model.nu*Nc)
    for (j, id) in enumerate(mpc.binary_controls)
        Nb = mpc.Nc_binary isa AbstractVector ? mpc.Nc_binary[j] : mpc.Nc_binary
        Nb = Nb < 0 ? Nc : min(Nb, Nc)
        for k in 1:Nb
            fbin[(k-1)*mpc.model.nu+id] = (mpc.umax[id] + mpc.umin[id])/2
        end
    end
    f -= fbin
    H += diagm(fbin .!= 0)

    # Collapse constant term in objective. The constant is the last column of the extended state,
    # which precedes the columns of the generalized parameters.
    if(!iszero(mpc.model.f_offset))
        ic = size(f_theta,2) - npp
        f += f_theta[:,ic]
        f_theta = f_theta[:,1:end .!= ic]
        H_theta = H_theta[1:end .!= ic, 1:end .!= ic]
    end
    # Contant offset in h enters similar to as reference (can be seen as reference r - h_offset)
    if(nrp > 0 && !iszero(mpc.model.h_offset))
        if mpc.settings.reference_preview && !mpc.settings.reference_condensation
            f .-= f_theta[:,nxp+1:nxp+nrp]*repeat(mpc.model.h_offset,mpc.Np)
        else
            f .-= f_theta[:,nxp+1:nxp+nrp]*mpc.model.h_offset
        end
    end

    # Square root of H, from the same stage weights (checked against H, which it has to reproduce)
    Hsqrt = hessian_sqrt(Γ,Cp'*Q*Cp,CQCf,S,R,fbin,N,Nc,nu,nx)
    if !isnothing(Hsqrt) && norm(Hsqrt'*Hsqrt-H) > 1e-8*max(norm(H),1)
        Hsqrt = nothing
    end
    return DenseObjective((H+H')/2,f[:],f_theta,H_theta,Hsqrt)
end

# Square root W^(1/2) of a positive semi-definite W (with its zero eigenvalues dropped),
# or nothing if W is indefinite
function psd_sqrt(W; tol=1e-12)
    λ,V = eigen(Symmetric((W+W')/2))
    λmax = max(maximum(λ),0.0)
    minimum(λ) < -tol*max(λmax,1.0) && return nothing
    keep = λ .> tol*λmax
    return Diagonal(sqrt.(λ[keep]))*V[:,keep]'
end

# Stacked matrix Hs with H = Hs'*Hs: the stage costs [x_k;u_k]'[CQC S;S' R][x_k;u_k] with
# x_k = Γ_k U (u_k = u_{Nc-1} after the control horizon), the terminal cost x_N'CQCf x_N and the
# regularization of the binary controls. Instead of forming H, its factor can then be computed by a
# QR factorization of Hs, which squares neither its condition number nor its rounding errors.
# TODO: The (small) stage weights CQC = Cp'*Q*Cp, CQCf and [CQC S;S' R] are still formed before their
# square roots are taken (psd_sqrt). Their square roots are known from the structure of the cost
# (see create_extended_cost), e.g., Q^(1/2)*Cp and R^(1/2) if S = 0, R^(1/2)*[-K I] for a
# prestabilizing feedback, and Rr^(1/2)*(u_k - u_{k-1}) for Δu, which would avoid these squares too
# (relevant for an ill-conditioned C or stage weights).
function hessian_sqrt(Γ,CQC,CQCf,S,R,fbin,N,Nc,nu,nx)
    nU = size(Γ,2)
    Sfull = iszero(S) ? zeros(nx,nu) : S
    Ws = psd_sqrt([CQC Sfull; Sfull' R]); isnothing(Ws) && return nothing
    Wf = psd_sqrt(CQCf); isnothing(Wf) && return nothing
    rows = Matrix{Float64}[]
    for k in 0:N-1
        Ek = zeros(nu,nU)
        j = min(k,Nc-1)
        Ek[:,j*nu+1:(j+1)*nu] = Matrix{Float64}(I,nu,nu)
        push!(rows, Ws*[Γ[k*nx+1:(k+1)*nx,:]; Ek])
    end
    push!(rows, Wf*Γ[N*nx+1:(N+1)*nx,:])
    for i in findall(fbin .!= 0)
        e = zeros(1,nU); e[i] = 1
        push!(rows, e)
    end
    return reduce(vcat,rows)
end

function ref_preview_cost(mpc,Γ,C_full,Q_full,Qf_full,H,f_theta,H_theta)
    # Reference preview mode: handle time-varying references
    # Needs to add terms for r to f_theta and H_theta
    # Recall that θ = [x0 r nd uprev]

    N,Nc = mpc.Np,mpc.Nc
    nu,ny = mpc.model.nu,mpc.model.ny
    nxp, nrp, ndp, nup, npp = get_parameter_dims(mpc)

    CQfull = kron(I(N+1),C_full'*Q_full);
    CQfull[end-size(C_full,2)+1:end,end-size(Qf_full,2)+1:end] .= C_full'*Qf_full
    Fr = -Γ'*CQfull
    Fr = Fr[:,ny+1:end] # First reference superfluous
    Hr = kron(I(N),Q_full)
    Hr[end-size(Q_full,1)+1:end,end-size(Q_full,2)+1:end] .= Qf_full
    if mpc.settings.reference_condensation
        Is = repeat(Matrix{Float64}(I,ny,ny),N)
        if(isempty(mpc.settings.traj2setpoint))
            # Default: weight the accuracy of first control more
            if(isempty(mpc.settings.condensation_weights))
                W = Matrix{Float64}(I, nu*Nc, nu*Nc)
                for i in 1:nu
                    W[i,i] = 1e6
                end
            else
                W = matrixify(mpc.settings.condensation_weights)
            end
            WinvHFr = (W/H)*Fr
            mpc.traj2setpoint = (WinvHFr*Is)\(WinvHFr)
        else
            mpc.traj2setpoint = mpc.settings.traj2setpoint
        end
        Fr *= Is
        Hr = Is'*Hr*Is
    end
    f_theta = Float64[f_theta[:,1:nxp] Fr f_theta[:,nxp+1:end]]

    tail = size(H_theta, 1) - nxp
    H_theta = Float64[H_theta[1:nxp, 1:nxp] zeros(nxp,nrp) H_theta[1:nxp,nxp+1:end];
                      zeros(nrp,nxp) Hr zeros(nrp,tail);
                      H_theta[nxp+1:end,1:nxp] zeros(tail,nrp) H_theta[nxp+1:end,nxp+1:end]]
    return f_theta, H_theta
end

function disturbance_preview_cost(mpc,F,Γ,CQCtot,C_full,Q_full,Qf_full,f_theta,H_theta)
    N = mpc.Np
    nxp, nrp, ndp, _, _ = get_parameter_dims(mpc)
    nxe = size(F,1)

    Ψ = disturbance_preview_predictor(mpc, F)
    # The state part of the disturbance coupling uses the same (positivity-filtered) stage and
    # terminal weights CQCtot as the main condensation; building it from the unfiltered
    # Q_full/Qf_full made the preview cost disagree with the main cost whenever the filter
    # dropped entries (e.g. a non-positive Qf standing for a zero terminal cost).
    Fd = Γ'*CQCtot*Ψ
    Hd = Ψ'*CQCtot*Ψ
    if !iszero(mpc.model.Dd)
        Ψ_future = Ψ[nxe+1:end, :]
        Γ_future = Γ[nxe+1:end, :]
        CY = kron(I(N), C_full)
        Γy = CY*Γ_future
        Ydd = kron(I(N), mpc.model.Dd[1:size(C_full,1), :])
        Qy = kron(I(N), Q_full)
        Qy[end-size(Qf_full,1)+1:end,end-size(Qf_full,2)+1:end] .= Qf_full
        Fd += Γy'*Qy*Ydd
        Hd += (CY*Ψ_future)'*Qy*Ydd + Ydd'*Qy*(CY*Ψ_future) + Ydd'*Qy*Ydd
    end
    split = nxp + nrp
    tail = size(H_theta,1) - split

    f_theta = Float64[f_theta[:,1:split] Fd f_theta[:,split+1:end]]
    H_theta = Float64[H_theta[1:split, 1:split] zeros(split,ndp) H_theta[1:split,split+1:end];
                      zeros(ndp,split) Hd zeros(ndp,tail);
                      H_theta[split+1:end,1:split] zeros(tail,ndp) H_theta[split+1:end,split+1:end]]
    return f_theta, H_theta
end

"""
    mpc2mpqp(mpc)

For a given MPC structure `mpc`, form the multi-parametric QP `mpQP`. 

"""
function mpc2mpqp(mpc::MPC)
    if(mpc.settings.reference_tracking && !iszero(mpc.model.uo) && !iszero(mpc.weights.R))
        @warn("Tracking and a direct penalty on u can yield steady-state error. 
Consider instead to:
1) Setting R=0 and Rr≠0               →  penalize change in u instead
2) Setting reference_tracking = false →  regulation to the operating point.")
    end

    F,G,C = create_extended_system(mpc) 
    Φ,Γ=state_predictor(F,G,mpc.Np,mpc.Nc);

    if isempty(mpc.objectives) # Normal, single objective, MPC
        weights = create_extended_cost(mpc,mpc.weights)
        nxe,nue= size(G)
        objective  = create_objective(mpc,F,Φ,Γ,C,weights,nue,nxe)
    else
        objective = create_variational_objective(mpc,Φ,Γ,C)
    end

    constraints = create_constraints(mpc,F,Φ,Γ)

    if(!isempty(mpc.move_blocks))
        objective,constraints = apply_move_block(mpc,objective,constraints)
    end

    # Resort based on priorities
    constraints = sort_constraints(constraints)
    
    # Remove redundant constraints
    if(mpc.settings.preprocess_mpqp)
        constraints = remove_redundant(constraints)
        constraints = remove_duplicate(constraints)
    end

    # (After the preprocessing, since merging one-sided constraints can also give crossed bounds)
    check_bounds(constraints)

    return MPQP(objective,constraints,get_stage_ids(constraints.A,length(constraints.bu),get_move_stages(mpc)))
end

# Throw an error if lower bounds exceed upper bounds (with the same tolerance as DAQP)
function check_bounds(c::DenseConstraints; tol=1e-6)
    any(vec(c.bl) .> vec(c.bu) .+ tol) || return
    throw(ArgumentError("The lower bound exceeds the upper bound for some constraints. " *
                        "If constraint tightening is used, the uncertainty is too large for the bounds: " *
                        "reduce the uncertainty, widen the bounds, or use a prestabilizing feedback."))
end

# Time step at which each control move (i.e., each decision variable) is first applied
function get_move_stages(mpc::MPC)
    nu = mpc.model.nu
    isempty(mpc.move_blocks) && return repeat(1:mpc.Nc,inner=nu)
    stages = Int[] # Same order of the moves as in apply_move_block
    for pass in 1:maximum(length,mpc.move_blocks), mb in mpc.move_blocks
        length(mb) < pass || push!(stages,1+sum(mb[1:pass-1]))
    end
    return stages
end

# Stage of each constraint: the stage of the last move that it depends on.
# (The first m-size(A,1) constraints are simple bounds.)
function get_stage_ids(A,m,move_stages)
    stage_ids = move_stages[1:m-size(A,1)]
    for a in eachrow(A)
        tol = 1e-10*maximum(abs,a;init=0.0)
        push!(stage_ids, maximum((s for (s,ai) in zip(move_stages,a) if abs(ai) > tol);init=1))
    end
    return stage_ids
end

function create_extended_system(mpc::MPC)
    F,G = mpc.model.F-mpc.model.G*mpc.K, mpc.model.G
    C = mpc.model.C
    nx,nr,nd,nuprev,np = get_parameter_dims(mpc)
    mpc.nr, mpc.nd, mpc.nuprev, mpc.np = nr, nd, nuprev, np
    nu = mpc.model.nu 

    if(nr > 0) # Reference tracking -> add reference to states
        if !mpc.settings.reference_preview
            F = cat(F,I(mpc.model.ny),dims=(1,2))
            G = [G;zeros(mpc.model.ny,nu)]
            C = [C -I(mpc.model.ny)] 
        end
    end

    if(mpc.model.nd > 0 && !mpc.settings.disturbance_preview) # add measurable disturbance
        F = cat(F,I(mpc.model.nd),dims=(1,2))
        F[1:nx,end-mpc.model.nd+1:end] .= mpc.model.Gd
        G = [G;zeros(mpc.model.nd,nu)]
        C = [C mpc.model.Dd]
    end

    if(nuprev > 0) # Penalizing Δu -> add uold to states 
        F = cat(F,zeros(nu,nu),dims=(1,2))
        F[end-nu+1:end,1:nx] .= -mpc.K
        G = [G;I(nu)]
        nye,nxe = size(C)
        C = [C zeros(nye,nu); mpc.K zeros(nu,nxe-nx) I(nu)]
    end

    if(!iszero(mpc.weights.R) && !iszero(mpc.K)) # terms from prestabilizing feedback
        C = [C; mpc.K zeros(nu,size(C,2)-nx)]
    end

    if(!iszero(mpc.model.f_offset)) # Add offset to states
        F = cat(F,1,dims=(1,2))
        F[1:nx,end] .= mpc.model.f_offset
        G = [G;zeros(1,nu)]
        C = [C zeros(size(C,1),1)]
    end
    return F::Matrix{Float64},G::Matrix{Float64}, C::Matrix{Float64}
end

function create_extended_cost(mpc::MPC, weights::MPCWeights;uids=1:mpc.model.nu)
    Q,R,Rr,S = copy(weights.Q), copy(weights.R), copy(weights.Rr), copy(weights.S)
    Qf = iszero(weights.Qf) && iszero(weights.Qfx) ? Q : copy(weights.Qf)
    nx,nr,nd,nuprev,np = get_parameter_dims(mpc)
    nu = mpc.model.nu
    nui = length(uids)


    if nr > 0 && !mpc.settings.reference_preview # Reference tracking -> add reference to states
        S = [S;zeros(mpc.model.ny,nui)]
    end

    if(mpc.model.nd > 0 && !mpc.settings.disturbance_preview) # add measurable disturbance
        S = [S;zeros(mpc.model.nd,nui)]
    end

    if(nuprev > 0) # Penalizing Δu -> add uold to states 
        Rrfull = zeros(nu,nu)
        Rrfull[uids,uids] .= Rr
        Q = cat(Q,Rrfull,dims=(1,2))
        Qf = cat(Qf,zeros(nu,nu),dims=(1,2))
        S = [S;-Rrfull[:,uids]];
        S[1:nx,:] -=mpc.K[uids,:]'*Rr
        R+=Rr
    end

    if(!iszero(R) && !iszero(mpc.K)) # terms from prestabilizing feedback
        Rfull = zeros(nu,nu)
        Rfull[uids,uids] .= weights.R
        Q = cat(Q,Rfull,dims=(1,2))
        Qf = cat(Qf,zeros(nu,nu),dims=(1,2))
        S[1:nx,:] -=mpc.K[uids,:]'*weights.R
    end

    if(!iszero(mpc.model.f_offset))
        S = [S;zeros(1,nui)]
    end

    return MPCWeights(Q,R,zeros(0,0),S,Qf,zeros(0,0),weights.Ex,weights.ex,weights.Eu,weights.eu)
end

function remove_redundant(c::DenseConstraints)
    A,bu,bl,W = c.A, c.bu, c.bl, c.W
    issoft,isbinary,prio = c.issoft, c.isbinary, c.prio
    nsimple = length(bu) - size(A,1)
    keep = collect(1:nsimple) # Don't remove simple bounds
    norm_factors = ones(nsimple)
    for (i,a) in enumerate(eachrow(A))
        id = nsimple+i
        norm_factor = norm(a)
        if norm_factor > 1e-10
            nz_id = findfirst(x -> abs(x) > 1e-12, a)
            if sign(a[nz_id]) < 0 # To ensure unique half planes, make sure first nonzero is zero 
                a.=-a.+0.0 #+0.0 to avoid -0.0
                bui = bu[id]
                bu[id] = -bl[id]
                bl[id] = -bui
                W[id,:] .=-W[id,:] .+ 0.0
            end
            if count(x -> abs(x) > 1e-12, a) == 1 # check if bound is a simple bound
                if nz_id <= nsimple  && prio[nz_id] == prio[id]
                    if issoft[nz_id] == issoft[id] && isbinary[nz_id] == isbinary[id]
                        if iszero(W[id,:]-W[nz_id,:])
                            bu[nz_id] = min(bu[nz_id],bu[id]/norm_factor)
                            bl[nz_id] = max(bl[nz_id],bl[id]/norm_factor)
                            continue
                        end
                    end
                end
            end
            push!(keep,nsimple+i) # Only add nonzero rows
            push!(norm_factors,1/norm_factor)
        end
    end
    if length(keep) < length(bu)
        keepA = keep[nsimple+1:end].-nsimple
        A = A[keepA,:].*norm_factors[nsimple+1:end]
        bu,bl,W=bu[keep].*norm_factors,bl[keep].*norm_factors,W[keep,:].*norm_factors
        issoft,isbinary,prio = issoft[keep],isbinary[keep],prio[keep]
    end
    return DenseConstraints(A,bu,bl,W,issoft,isbinary,prio)
end

function find_duplicate_rows(A::AbstractMatrix; digits=6)
    # Group by rounded values
    row_groups = Dict{Vector{Float64}, Vector{Int}}()
    order = Vector{Float64}[]
    for i in 1:size(A, 1)
        # Round the row to handle floating point jitter
        row = round.(A[i, :], digits=digits)

        if haskey(row_groups, row)
            push!(row_groups[row], i)
        else
            row_groups[row] = [i]
            push!(order,row)
        end
    end
    return [row_groups[row] for row in order]
end

function remove_duplicate(c::DenseConstraints)
    A,bu,bl,W = c.A, c.bu, c.bl, c.W
    issoft,isbinary,prio = c.issoft, c.isbinary, c.prio

    nsimple = length(bu) - size(A,1)
    idsA = nsimple+1:length(bu)
    Aext = [A W[idsA,:] issoft[idsA] isbinary[idsA] prio[idsA]]
    duplicate_map = find_duplicate_rows(Aext)

    if(length(duplicate_map) == size(A,1)) # No duplicates
        return c 
    end

    A_new = zeros(length(duplicate_map),size(A,2))
    bu_new = [bu[1:nsimple];zeros(length(duplicate_map))]
    bl_new = [bl[1:nsimple];zeros(length(duplicate_map))]
    W_new = [W[1:nsimple,:];zeros(length(duplicate_map),size(W,2))]
    issoft_new = [issoft[1:nsimple];falses(length(duplicate_map))]
    isbinary_new = [isbinary[1:nsimple];falses(length(duplicate_map))]
    prio_new = [prio[1:nsimple];zeros(Cint,length(duplicate_map))]
    for i in 1:length(duplicate_map)
        # TODO, correctly handle prios
        id =  duplicate_map[i][1]
        A_new[i,:] = A[id,:]
        ids = duplicate_map[i].+nsimple
        id+=nsimple # To go account for simple bounds
        bu_new[nsimple+i]= minimum(bu[ids])
        bl_new[nsimple+i] = maximum(bl[ids])
        W_new[nsimple+i,:] = W[id,:]
        issoft_new[nsimple+i] = issoft[id]
        isbinary_new[nsimple+i] = isbinary[id]
        prio_new[nsimple+i] = prio[id]
    end

    return DenseConstraints(A_new,bu_new,bl_new,W_new,issoft_new,isbinary_new,prio_new)
end

function apply_move_block(mpc::MPC, obj::DenseObjective, c::DenseConstraints)
    nu = mpc.model.nu
    nu_bounds = length(mpc.umax)

    nUold = nu*mpc.Nc 
    nUnew = sum(length(mb) for mb in mpc.move_blocks)

    new_id,T,counter = 1,zeros(nUold,nUnew),collect(1:nu)
    keep = Int[]
    for pass in 1:maximum(length,mpc.move_blocks)
        for (iu,mb) in enumerate(mpc.move_blocks)
            length(mb) < pass  && continue # No more blocks for control iu
            # The last block covers the remaining steps of the control horizon (the control is held
            # after Nc), which depends on the blocks of the other controls through Nc
            block = length(mb) != pass ? mb[pass] : mpc.Nc - (counter[iu]-iu)÷nu
            T[counter[iu]:nu:counter[iu]+nu*(block-1),new_id] .= 1
            counter[iu] <= nu_bounds*mpc.Nc && append!(keep,counter[iu])
            counter[iu]+=nu*block
            new_id +=1
        end
    end
    new_obj = DenseObjective(T'*obj.H*T, T'*obj.f, T'*obj.f_theta, obj.H_theta,
                             isnothing(obj.Hsqrt) ? nothing : obj.Hsqrt*T)

    append!(keep,nu_bounds*mpc.Nc+1:length(c.bu))

    # Remove superfluous control bounds
    Anew = !iszero(mpc.K) ? c.A[keep,:]*T : c.A*T # control bounds are in A if prestabilizing feedback
    new_c = DenseConstraints(Anew, c.bu[keep], c.bl[keep], c.W[keep,:], c.issoft[keep], c.isbinary[keep], c.prio[keep])
    return new_obj,new_c
end

function sort_constraints(c::DenseConstraints)
    ns = length(c.prio)-size(c.A,1)
    order = sortperm(c.prio[ns+1:end])
    Anew = c.A[order,:]
    order = [1:ns; order .+ ns] # Offset correctly
    return DenseConstraints(Anew, c.bu[order], c.bl[order], c.W[order,:], 
                            c.issoft[order], c.isbinary[order], c.prio[order])
end

function MPQP(obj::DenseObjective, c::DenseConstraints, stage_ids)
    # Setup sense
    senses = zeros(Cint,length(c.bu)); 

    # ignore constraints which have inf bounds
    for i in 1:length(c.bu)
        if(c.bu[i] > 1e20 && c.bl[i] < -1e20)
            senses[i] = DAQP.IMMUTABLE
        elseif abs(c.bu[i]-c.bl[i]) < 1e-12
            senses[i] = DAQP.EQUALITY
        end
    end
    # Mark soft constrints  
    senses[c.issoft[:]].+=DAQP.SOFT

    # Mark binary constraints
    senses[c.isbinary[:]].+=DAQP.BINARY

    # Replace Infs for codegen
    clamp!(c.bu,-1e30,1e30)
    clamp!(c.bl,-1e30,1e30)

    break_points = unique(i->c.prio[i], eachindex(c.prio))[2:end].-1;
    break_points = Cint.(break_points)
    isempty(break_points) || push!(break_points,length(c.prio))

    m,n = length(c.bu),length(obj.f)
    is_symmetric = isapprox(obj.H, obj.H', rtol=1e-9)
    mpQP = MPQP(obj.H,obj.f,obj.H_theta,obj.f_theta,
                c.A,c.bu,c.bl,c.W, senses, c.prio, break_points,
                any(c.isbinary),is_symmetric,
                zeros(m),ones(m),-ones(m),zeros(n),
                is_symmetric ? factor_from_sqrt(obj.Hsqrt,n) : nothing, stage_ids)
end
function create_variational_objective(mpc::MPC,Φ,Γ,Cp)
    N,Nc = mpc.Np,mpc.Nc
    nu = mpc.model.nu

    weights = [create_extended_cost(mpc,first(c);uids=last(c)) for c in mpc.objectives]
    uids = last.(mpc.objectives)


    n_players = length(mpc.objectives)
    #
    # first make sure that the uids  
    uids_unsorted = reduce(vcat,uids)
    uids_sorted = sort(uids_unsorted)
    if length(uids_sorted) != nu || any(uids_sorted[i] != i for i in 1:nu)
        throw(ArgumentError("The controls have to be fully partitioned")) 
    end
    
    Γs = Matrix{Float64}[]
    Uids = Vector{Int}[]
    nU,nth = size(Γ,2),size(Φ,2)
    for i in 1:n_players
        Uid = vec(uids[i] .+ (0:nu:nU-nu)')
        push!(Γs,Γ[:,Uid])
        push!(Uids,Uid)
    end

    H = zeros(nU,nU)
    f_theta = zeros(nU,nth)
    for i in 1:n_players
        nui = length(uids[i])
        CQCtot  = kron(I(N),Cp'*weights[i].Q*Cp);
        CQCtot = cat(CQCtot,Cp'*weights[i].Qf*Cp,dims=(1,2))
        for j in 1:n_players
            H[Uids[i],Uids[j]] = Γs[i]'*CQCtot*Γs[j]
            # TODO handle S if prestabilizing feedback
            if i == j
                H[Uids[i],Uids[i]] .+= kron(I(Nc),weights[i].R)
                H[Uids[i][end-nui+1:end],Uids[i][end-nui+1:end]] .+= (N-Nc)*weights[i].R
            end
        end
        f_theta[Uids[i],:] = Γs[i]'*CQCtot*Φ

        # From x'Su
        Stot = [kron(I(Nc),weights[i].S);zeros((N-Nc+1)*nth,Nc*nui)]
        Stot[Nc*nth+1:N*nth,end-nui+1:end] = repeat(weights[i].S,N-Nc,1) # Due to Nc
        GS = Γs[i]'*Stot
        H[Uids[i],Uids[i]] .+= (GS + GS')
        f_theta[Uids[i],:] .+= Stot'*Φ
    end
    return DenseObjective(H, zeros(nU),f_theta,zeros(0,0))
end

# Cholesky factor of the Hessian of mpQP (from its square root if formed, see factor_from_sqrt)
hessian_factor(mpQP) = (hasproperty(mpQP,:Hchol) && !isnothing(mpQP.Hchol)) ? mpQP.Hchol :
    cholesky((mpQP.H+mpQP.H')/2)

# Cholesky factor of H = Hs'*Hs from a QR factorization of Hs (nothing if Hs is not given or
# the factor is (numerically) singular, for which H is used instead)
function factor_from_sqrt(Hs,n)
    (isnothing(Hs) || size(Hs,1) < n) && return nothing
    Rf = Matrix(qr(Hs).R)
    Rf = Diagonal(sign.(diag(Rf)))*Rf # Positive diagonal
    d = diag(Rf)
    (any(iszero,d) || minimum(d) < 1e-10*max(maximum(d),1.0)) && return nothing
    return Cholesky(Rf,'U',0)
end
