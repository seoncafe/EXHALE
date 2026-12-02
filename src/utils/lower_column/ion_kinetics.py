"""Fixed-source equilibrium of positive ions, negative ions, and electrons.

The coordinates are log total positive charge and log population ratios
within each sign of charge. Both signs have the same total at every Newton
iterate and every implicit continuation step. Only reachable species enter
logarithms. The electron inventory also supplies an independent rate check.
"""
from dataclasses import dataclass, field
import math

import numpy as np
from scipy.linalg import eig
from scipy.optimize import least_squares
from scipy.special import logsumexp

from .ion_reactions import (coefficient, nonnegative, selected_temperature_fit, validate_rate_scales,
                           validate_stoichiometry)


@dataclass
class IonKineticsResult:
    converged: bool = False
    refusal_reason: str = ''
    cation_densities: dict = field(default_factory=dict)
    anion_densities: dict = field(default_factory=dict)
    electron_density: float | None = None
    reaction_rates: dict = field(default_factory=dict)
    neutral_tendencies: dict = field(default_factory=dict)
    destruction_fractions: dict = field(default_factory=dict)
    equation_relative_residuals: dict = field(default_factory=dict)
    charge_relative_residual: float | None = None
    electron_relative_residual: float | None = None
    active_species: tuple = ()
    zero_species: tuple = ()
    sufficient_existence_class: str = 'outside'
    neutral_manifold_eigenvalues: tuple = ()
    second_solution_relative_difference: float | None = None
    evaluations: int = 0
    rate_scales: dict = field(default_factory=dict)
    stability_status: str = 'not_evaluated'


class NoSteadyState(Exception):
    pass


def _log_positive(values):
    with np.errstate(divide='ignore'):
        return np.log(values)


class NeutralCoordinates:
    def __init__(self, signs):
        self.groups = [np.flatnonzero(signs == s) for s in (1, -1)]
        self.basis = np.zeros((len(signs), len(signs)-1))
        self.basis[:, 0] = 1.
        col = 1
        for group in self.groups:
            for i in group[:-1]:
                self.basis[i, col] = 1.
                col += 1

    def unpack(self, x):
        raw = self.basis[:, 1:] @ x[1:]
        logs = raw.copy()
        derivative = self.basis.copy()
        for g in self.groups:
            fractions = raw[g] - logsumexp(raw[g])
            logs[g] = x[0] + fractions
            derivative[g, 1:] -= np.exp(fractions) @ self.basis[g, 1:]
        return logs, derivative


def _reachable(reactions, catalog, nd, initial, temperature, photo, provider, scales):
    active = set(initial)
    waiting = list(reactions)
    available = {r.identifier for r in reactions}
    rows = []
    while waiting:
        later = []
        before = len(active)
        for r in waiting:
            charged = {s for s in r.reactants if catalog[s].charge}
            if not charged <= active:
                later.append(r)
                continue
            neutral = [s for s in r.reactants if not catalog[s].charge]
            if any(nd[s] == 0 for s in neutral):
                continue
            if r.other_temperature_fits:
                chosen, _, _ = selected_temperature_fit(r, temperature)
                if chosen is not None and chosen not in available:
                    raise ValueError('Missing applicable temperature fit: '+chosen)
            base = nonnegative(provider(r, temperature, photo), r.identifier)
            if provider is not coefficient and r.law not in ('wind', 'lit'):
                if base != coefficient(r, temperature, photo):
                    raise ValueError('Callback differs from the unscaled coefficient: '+r.identifier)
            k = nonnegative(base*scales.get(r.identifier, 1.), r.identifier)
            if k:
                logk = math.log(k) + math.fsum(r.reactants[s]*math.log(nd[s]) for s in neutral)
                rows.append((r, logk))
                active.update(s for s in r.products if s != 'Photon' and catalog[s].charge)
        if len(active) == before:
            break
        waiting = later
    return tuple(sorted(active)), rows


def _existence(active, species, rows):
    positive = {s for s in active if species[s].charge == 1}
    anions = set(active) - positive - {'e-'}
    sinks = set()
    detached = set()
    for r, _ in rows:
        left = tuple(sorted(s for s,n in r.reactants.items() if species[s].charge for _ in range(n)))
        right = tuple(sorted(s for s,n in r.products.items()
                             if s != 'Photon' and species[s].charge for _ in range(n)))
        if not right:
            sinks.add(left)
        if right == ('e-',) and len(left) == 1:
            detached.add(left[0])
        # The sufficient proofs assume fixed injection, charge transfer,
        # recombination, and electron attachment/detachment linear in n_e/n_a.
        if (sum(s in positive for s in right) > sum(s in positive for s in left)
                or (sum(s in anions for s in right) > sum(s in anions for s in left)
                    and left != ('e-',))):
            return 'outside'
    # On the electron-free invariant face only mutual losses are needed.
    recombine = 'e-' not in active or all(tuple(sorted((s,'e-'))) in sinks for s in positive)
    if recombine and all(tuple(sorted((s,a))) in sinks for s in positive for a in anions):
        return 'a'
    if recombine and anions <= detached:
        return 'b'
    return 'outside'


class IonBalance:
    def __init__(self, names, signs, rows, injections, tolerance, budget):
        self.coords = NeutralCoordinates(signs)
        self.signs = signs
        self.tol = tolerance
        self.budget = budget
        self.evals = 0
        self.power = np.array([[r.reactants.get(s, 0) for s in names] for r,_ in rows],
                              dtype=float).reshape(len(rows),len(names))
        self.change = np.array([[r.products.get(s, 0)-r.reactants.get(s, 0)
                                 for r,_ in rows] for s in names], dtype=float)
        self.logk = np.array([v for _,v in rows])
        # The total-cation equation cancels all internal ion transfers
        # analytically. It stays well conditioned when transfers are fast.
        sums = np.vstack((np.eye(len(names)), signs == 1))
        stoich = sums @ self.change
        self.prod = _log_positive(stoich.clip(min=0))
        self.loss = _log_positive((-stoich).clip(min=0))
        self.log_source = _log_positive(sums @ injections)
        self.sums = sums
        if np.any(np.all(np.isneginf(self.loss), axis=1)):
            raise NoSteadyState('reachable inventory has no destruction channel')

        # A closed group of charge carriers can have a large internal
        # transfer flux while having no way to drain the injected charge.
        for sign in (1, -1):
            members = np.flatnonzero(signs == sign)
            block = self.change[members]
            removed = block < 0
            produced = block > 0
            drains = np.any(removed[:, block.sum(axis=0) < 0], axis=1)
            while drains.any():
                transfers = produced[drains].any(axis=0)
                extended = drains | removed[:, transfers].any(axis=1)
                if np.array_equal(extended, drains):
                    break
                drains = extended
            if not np.all(drains):
                trapped = ', '.join(names[i] for i in members[~drains])
                raise NoSteadyState('no destruction path for '+trapped)

    def initial_state(self, injected, rows):
        # Balance injection against binary destruction to set a charge scale.
        # One diagonal balance with partners frozen estimates populations of
        # the transfer products, including species without external injection.
        binary = [k for (_, k), a, delta in zip(rows, self.power, self.change.T)
                  if sum(a) == 2 and sum(delta[self.signs == 1]) < 0]
        start = np.zeros(len(self.signs)-1)
        if injected and binary:
            start[0] = 0.5*(math.log(injected)-min(binary))
        initial, _ = self.coords.unpack(start)
        events = self.logk + self.power @ initial
        gain = np.logaddexp(self.log_source[:-1], logsumexp(self.prod[:-1]+events, axis=1))
        loss = logsumexp(self.loss[:-1]+events, axis=1)
        guess = initial + gain - loss
        offset = 1
        for group in self.coords.groups:
            length = len(group)-1
            start[offset:offset+length] = guess[group[:-1]]-guess[group[-1]]
            offset += length
        return start

    def equations(self, x, previous=None, log_dt=0.):
        if self.evals >= self.budget:
            raise NoSteadyState('evaluation budget exhausted')
        self.evals += 1
        logs, tangent = self.coords.unpack(x)
        rates = self.logk + self.power @ logs
        dr = self.power @ tangent
        pro = self.prod + rates
        loss = self.loss + rates
        src = self.log_source
        total_loss = logsumexp(loss, axis=1)
        storage = None
        if previous is not None:
            groups = _log_positive(self.sums)
            src = np.logaddexp(src, logsumexp(groups + previous,axis=1)-log_dt)
            storage = groups + logs - log_dt
            total_loss = np.logaddexp(total_loss, logsumexp(storage, axis=1))
        total_prod = np.logaddexp(src, logsumexp(pro, axis=1))
        derivative = (np.exp(pro-total_prod[:,None])-np.exp(loss-total_loss[:,None])) @ dr
        if storage is not None:
            derivative -= np.exp(storage-total_loss[:,None]) @ tangent
        return total_prod-total_loss, derivative

    def solve(self, start):
        # Grow the implicit time step from one local turnover time, then
        # drop storage entirely for the stationary Newton solve.
        x = start.copy()
        for stage in range(3):
            previous, _ = self.coords.unpack(x)
            dtlog = start[0] - self.log_source[-1] + stage*math.log(100.)
            if not np.isfinite(dtlog):
                dtlog = 0.
            state = previous if stage < 2 else None
            last = None
            def evaluate(y):
                nonlocal last
                if last is None or not np.array_equal(y,last[0]):
                    last = (y.copy(), *self.equations(y,state,dtlog))
                return last
            result = least_squares(lambda y:evaluate(y)[1], x, jac=lambda y:evaluate(y)[2],
                                   ftol=None, xtol=1e-14, gtol=1e-14,
                                   max_nfev=max(1,self.budget-self.evals))
            x = result.x
        residual, jac = self.equations(x)
        step = np.linalg.lstsq(jac,-residual,rcond=None)[0]
        if max(abs(residual)) > self.tol or max(abs(step)) > self.tol:
            raise NoSteadyState('stationary rate residual or Newton correction exceeds tolerance')
        return self.coords.unpack(x)[0]

    def stability(self, logs, rates):
        # Eliminate the most populous species using signed charge neutrality.
        pivot = int(np.argmax(logs))
        keep = np.arange(len(logs)) != pivot
        density = np.exp(logs)
        physical = self.change @ (rates[:,None]*self.power/density)
        reduced = physical[keep][:,keep] - np.outer(physical[keep,pivot],
                                                    self.signs[keep]/self.signs[pivot])
        # Roundoff on the fastest time scale can dominate a slow eigenvalue.
        # Use this scale to select the precision, never to change its sign.
        scale = np.linalg.norm(reduced, np.inf)
        try:
            values, left, right = eig(reduced, left=True, right=True)
            overlap = np.abs(np.sum(left.conj() * right, axis=0))
            # scipy normalizes both sets of eigenvectors. Their overlap
            # estimates sensitivity to perturbations of a nonnormal matrix.
            error_scale = 64 * len(reduced) * np.finfo(float).eps * scale
            if np.all(np.isfinite(values)):
                resolved = np.abs(values.real) * overlap > error_scale
                fastest_growth = np.argmax(values.real)
                if np.all(resolved) or (values[fastest_growth].real > 0
                                        and resolved[fastest_growth]):
                    return tuple(values), 'stable' if max(values.real) < 0 else 'unstable'
        except np.linalg.LinAlgError:
            pass
        return self.slow_modes(density, rates, pivot)

    def slow_modes(self, density, rates, pivot):
        import mpmath

        ctx = mpmath.mp.clone()
        indices = [i for i in range(len(density)) if i != pivot]
        previous = None
        for digits in (45, 65, 95):
            ctx.dps = digits
            jac = ctx.matrix(len(density))
            for reaction, species in zip(*np.nonzero(self.power)):
                derivative = (ctx.mpf(float(rates[reaction]))
                              * int(self.power[reaction, species])
                              / ctx.mpf(float(density[species])))
                for product in np.flatnonzero(self.change[:, reaction]):
                    jac[int(product), int(species)] += (
                        int(self.change[product, reaction]) * derivative)
            reduced = ctx.matrix([[jac[i,j] - jac[i,pivot] * int(self.signs[j])
                                   * int(self.signs[pivot]) for j in indices]
                                  for i in indices])
            try:
                values = ctx.eig(reduced, left=False, right=False)
            except (ArithmeticError, ctx.NoConvergence):
                continue
            right = max(ctx.re(value) for value in values)
            # Confirm the slowest rate at two precisions. A zero or a sign
            # indistinguishable from eigensolver roundoff stays unresolved.
            floor = 64 * len(indices) * ctx.eps * ctx.mnorm(reduced, 'inf')
            if abs(right) > floor:
                if previous is not None and abs(right-previous) <= abs(right)*1e-8:
                    eigen = tuple(complex(value) for value in values)
                    if np.all(np.isfinite(eigen)) and max(v.real for v in eigen) != 0:
                        return eigen, 'stable' if right < 0 else 'unstable'
                previous = right
            else:
                previous = None
        return (), 'unresolved'


def steady_ions(cat, an, neutral, temperature, species, reactions, photo,
                provider, scales, tolerance, budget):
    temperature = nonnegative(temperature, 'temperature_K')
    tolerance = nonnegative(tolerance,'relative_tolerance')
    if temperature == 0 or not 0 < tolerance < 1 or type(budget) is not int or budget < 1:
        raise ValueError('Invalid temperature, relative tolerance or evaluation budget')
    if 'e-' not in species or species['e-'].charge != -1 or species['e-'].elements:
        raise ValueError('Species table must contain the electron')
    for s,sp in species.items():
        if type(sp.charge) is not int or sp.charge not in (-1,0,1):
            raise ValueError('Invalid charge: '+s)
    reactions = tuple(reactions)
    ids = [r.identifier for r in reactions]
    if len(ids) != len(set(ids)):
        raise ValueError('Duplicate reaction identifier')
    scales = validate_rate_scales(scales,ids)
    nd = {}
    src = {}
    for values,charge,target in ((cat,1,src),(an,-1,src),(neutral,0,nd)):
        for s,value in values.items():
            if s not in species or s=='e-' or species[s].charge != charge:
                raise ValueError('Invalid species in density or injection: '+s)
            target[s] = nonnegative(value,s)
    for r in reactions:
        validate_stoichiometry(r,species)
        for s in r.reactants:
            if species[s].charge == 0 and s not in nd:
                raise ValueError('Missing neutral density: '+s)
    p = math.fsum(src[s] for s in cat)
    h = math.fsum(src[s] for s in an)
    if h > p:
        raise ValueError('Anion injection exceeds cation injection')
    src['e-'] = p-h
    names,rows = _reachable(reactions,species,nd,[s for s,v in src.items() if v],
                            temperature,photo,provider or coefficient,scales)
    cls = _existence(names,species,rows)
    ions = [s for s in species if species[s].charge]
    balance = None
    stability_status = 'not_evaluated'
    def refuse(reason):
        return IonKineticsResult(refusal_reason=reason, stability_status=stability_status, sufficient_existence_class=cls,
                                 evaluations=balance.evals if balance else 0,rate_scales=scales)
    try:
        with np.errstate(over='raise',invalid='raise',divide='raise'):
            logs = np.array([])
            difference = 0.
            eigen = ()
            if names:
                q = np.array([species[s].charge for s in names])
                balance = IonBalance(names,q,rows,np.array([src.get(s,0.) for s in names]),
                                     tolerance,budget)
                if not np.any(q == 1) or not np.any(q == -1):
                    return refuse('reachable charged system cannot be neutral')
                start = balance.initial_state(p, rows)
                logs = balance.solve(start)
                start[0] += math.log(10.)
                try:
                    other = balance.solve(start)
                except NoSteadyState as error:
                    return refuse('second solve did not reproduce the first: '+str(error))
                difference = max(-np.expm1(-abs(other-logs)))
                if difference > 1e-10:
                    return refuse('distinct steady states found')
            log_rates = np.array([v for _, v in rows])
            if balance is not None:
                log_rates += balance.power @ logs
            rates = np.exp(log_rates)
            density = dict.fromkeys(ions,0.)
            density.update(zip(names,np.exp(logs)))
            if any(density[s] == 0 for s in names) or np.any(rates == 0):
                return refuse('positive active density or event rate below floating-point range')
            if balance:
                eigen, stability_status = balance.stability(logs,rates)
                if stability_status == 'unresolved':
                    return refuse('neutral-manifold stability numerically unresolved')
                if stability_status == 'unstable':
                    return refuse('steady state not locally stable')
            else:
                stability_status = 'zero_injection'
            events = dict.fromkeys(ids,0.)
            tendency = dict.fromkeys((s for s in species if species[s].charge==0),0.)
            prod = {s:src.get(s,0.) for s in ions}
            sinks = {s:{} for s in ions}
            for (r,_),v in zip(rows,rates):
                events[r.identifier] = float(v)
                for s in r.products.keys() | r.reactants.keys():
                    if s=='Photon':
                        continue
                    net = (r.products.get(s,0)-r.reactants.get(s,0))*v
                    if s in tendency:
                        tendency[s] += net
                    elif net>0:
                        prod[s] += net
                    elif net<0:
                        sinks[s][r.identifier] = -net
            def residual(a,b):
                return abs(a-b)/max(a,b) if max(a,b)>0 else 0.
            losses = {s:math.fsum(sinks[s].values()) for s in ions}
            eq = {s:residual(prod[s],losses[s]) for s in ions}
            cats = {s:density[s] for s in ions if species[s].charge==1}
            ans = {s:density[s] for s in ions if species[s].charge==-1 and s!='e-'}
            charge_error = residual(math.fsum(cats.values()),math.fsum([*ans.values(),density['e-']]))
            if not all(math.isfinite(x) for x in (*eq.values(),charge_error,*tendency.values())):
                return refuse('nonfinite inventory or residual')
            if max(charge_error,max(eq.values()))>tolerance:
                return refuse('physical rate or charge residual exceeds tolerance')
            return IonKineticsResult(converged=True,cation_densities=cats,anion_densities=ans,
                electron_density=density['e-'],reaction_rates=events,neutral_tendencies=tendency,
                destruction_fractions={s:{i:v/losses[s] for i,v in sink.items()} for s,sink in sinks.items()},
                equation_relative_residuals=eq,charge_relative_residual=charge_error,
                electron_relative_residual=eq['e-'],active_species=names,
                zero_species=tuple(s for s in ions if s not in names),sufficient_existence_class=cls,
                neutral_manifold_eigenvalues=eigen,stability_status=stability_status,second_solution_relative_difference=difference,
                evaluations=balance.evals if balance else 0,rate_scales=scales)
    except (NoSteadyState, FloatingPointError, OverflowError, np.linalg.LinAlgError) as error:
        prefix = 'no steady state found (outside the proven classes): ' if cls=='outside' else ''
        return refuse(prefix+str(error))
