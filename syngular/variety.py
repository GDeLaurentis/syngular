import functools
import mpmath
import numpy
import random
import re
import sympy
import syngular
import warnings

from copy import copy, deepcopy
from packaging import version

from pyadic import ModP

from mpmath.libmp.libhyper import NoConvergence

from .tools import RootNotInFieldError, RootPrecisionError
from .field import Field
from .polynomial import Monomial, Polynomial
from .settings import TemporarySetting, with_other_cas_compatible_str

if version.parse(sympy.__version__) < version.parse('1.14'):
    # See sympy issue #23861, fixed in sympy pull request #27650
    # this fixes a weird bug where sympy does not respect precision even if mpmath.mp.dps precision is set
    # (sympy seems to use mpmath as backhand)
    equation = sympy.sympify(f"x - 1.{'0' * (mpmath.mp.dps - 10)}1")
    sympy.nroots(equation, n=mpmath.mp.dps, maxsteps=500)


class SliceDimensionError(AssertionError):
    def __init__(self, slice_dim, guessed_dim):
        self.slice_dim = slice_dim
        self.guessed_dim = guessed_dim
        super().__init__(f"The dimension of the semi-numerical ideal was {slice_dim} instead of zero: the solution is not a set of points.")


def retry_to_find_root(max_tries=100):
    def retry_to_find_root_decorator(func):
        @functools.wraps(func)
        def wrapper(self, field, base_point={}, directions=None, valuations=tuple(), indepSetNbr=None, indepSet='guess',
                    seed=None, verbose=False, directions_analytic_check=False, dimension_guess='max', random_linear_slice=False):

            if random_linear_slice:
                if field.name not in ['finite field', 'Fp']:
                    raise ValueError("Random linear slicing is currently supported only over finite fields.")
                if base_point:
                    raise ValueError("Random linear slicing does not support a prescribed base_point.")

            if indepSetNbr is not None and indepSet == 'guess':
                indepSet = indepSetNbr
                warnings.warn(
                    "Key word argument 'indepSetNbr' is deprecated and will be removed in a future version. "
                    "Please use 'indepSet' instead.", DeprecationWarning, stacklevel=2
                )

            if indepSet == 'guess' and self._symbolic_gb_time_lower_bound < 3:  # check if indep set can be computed quickly
                if verbose:
                    print("At first try, trying to compute the indepSets. ", end="")
                with TemporarySetting("syngular", "TIMEOUT", 3):
                    try:
                        self.indepSets
                        indepSet = None  # if this suceeds there is no reason to guess
                        if verbose:
                            print("IndepSet computation is cheap. Will compute it.")
                    except TimeoutError:
                        self._symbolic_gb_time_lower_bound = max(self._symbolic_gb_time_lower_bound, 3)
                        if verbose:
                            print("Gave up after 3 seconds. Will proceed with guesses.")
            elif indepSet in ('guess', 'force guess', 'force-guess'):
                indepSet = 'guess'
            elif isinstance(indepSet, str):
                raise ValueError(f"Invalid string for indepSet: {indepSet}. Expected 'guess', 'force guess' or 'force-guess'.")

            if dimension_guess not in ('max', 'step'):
                raise ValueError(f"Invalid dimension_guess: {dimension_guess}. Expected 'max' or 'step'.")
            current_guess = dimension_guess

            if base_point != {} and indepSet not in [None, 'guess']:
                return func(self, field, base_point=base_point, directions=directions, valuations=valuations,
                            indepSet=indepSet, seed=seed, verbose=verbose, directions_analytic_check=directions_analytic_check,
                            dimension_guess=current_guess, random_linear_slice=random_linear_slice)
            else:
                for try_nbr in range(max_tries):
                    try:
                        res = func(self, field, base_point=base_point, directions=directions, valuations=valuations,
                                   indepSet=indepSet, seed=seed, verbose=verbose, directions_analytic_check=directions_analytic_check,
                                   dimension_guess=current_guess, random_linear_slice=random_linear_slice)
                        break
                    except (RootNotInFieldError, RootPrecisionError, NoConvergence, AssertionError,
                            *((TimeoutError, ) if indepSet == "guess" else ())) as e:
                        if isinstance(e, SliceDimensionError) and indepSet == 'guess' and current_guess != 'max':
                            current_guess = e.guessed_dim + 1  # step one at a time to allow finding lower-dimensional components
                        if try_nbr != max_tries - 1:
                            if verbose:
                                print(f"Caught {type(e).__name__}({e}) at try number {try_nbr}, retrying...")
                            if seed is not None:  # maintain pseudo-randomness, but change seed, else retring has no effect.
                                random.seed(seed)
                                seed += random.randint(10 ** 5, 10**6)
                            continue
                        else:
                            if isinstance(e, SliceDimensionError):
                                raise AssertionError(f"Could not find a solution in {field} after {max_tries} attempts. {e}") from e
                            raise type(e)(f"Could not find a solution in {field} after {max_tries} attempts. {e}")
                return res
        return wrapper
    return retry_to_find_root_decorator


class Variety_of_Ideal:

    @with_other_cas_compatible_str
    @retry_to_find_root(max_tries=100)
    def point_on_variety(self, field, base_point={}, directions=None, valuations=tuple(), indepSet='guess',
                         seed=None, verbose=False, directions_analytic_check=False, dimension_guess='max', random_linear_slice=False):
        """Generate a representative point on or close to the variety associated to this ideal.
        The point is 'valuations' away from the exact variety, in the directions specified by 'directions'.
        If 'directions' are not provided, pick the first n=codim simplest generators from 'self'.
        If the ideal is not prime, an irreducible branch will be picked at random.
        If independent sets are too hard to compute, they will be guessed, you can provide codim_upper_bound to help.
        `dimension_guess`:
            - 'max' uses the greatest previously observed dimension, updating it during retries.
            - 'step' starts from the codimension bound on each call, increasing the guessed dimension one at a time
               when a positive-dimensional slice is encountered.
        """

        from .ideal import Ideal
        from .qring import QuotientRing

        assert all([isinstance(valuation, str) or abs(valuation) >= 0 for valuation in valuations])
        original_self = self
        self = deepcopy(self)   # don't modify self within this function

        random.seed(seed)

        # do not modify directions, in case re-try is triggered, better the input is identical
        directions = deepcopy(directions)
        directions = list(directions) if directions is not None else directions
        # handle directions, i.e. the generators of the sub-ideal of maximal codimension
        if directions is not None and directions != [] and field.name == "finite field":
            if verbose:
                print("Warning: directions passed with a finite field. Discarding them.")
            directions = []
        if directions is None or directions == []:
            directions = []
            if field.name != "finite field":
                if verbose:
                    print("Directions not provided, obtaining them from ideal generators.")
                for poly in sorted(self.generators, key=lambda x: len(x)):
                    if Ideal(self.ring, directions + [poly, ]).codim > Ideal(self.ring, directions).codim:
                        directions += [poly, ]
                    if len(directions) == self.codim:
                        break
                assert Ideal(self.ring, directions).codim == self.codim
                if verbose:
                    print(f"Selected directions: {directions}")
        elif directions_analytic_check:
            # make sure the provided directions make sense, given the ideal (they need to belong to it)
            # if this is not triggered, then the check is perfomed numerically later. The analytic check can be expensive.
            for direction in directions:
                if Polynomial(direction, Field("rational", 0, 0)) not in self:
                    raise Exception(f"Invalid direction, {direction} was not in {self}. Analytical membership check failed.")
        # make sure provided directions are expanded strings
        for i, direction in enumerate(directions):
            if isinstance(direction, sympy.core.Basic):
                directions[i] = str(sympy.expand(direction))

        # handle valuations - if valuations == tuple() return a point exactly on the variety
        if field.name == "padic":
            prime, iterations = field.characteristic, field.digits
            if valuations == tuple():
                valuations = tuple(field.digits for _ in directions)
            else:
                if len(valuations) != len(directions):
                    raise ValueError(
                        f"Too {'few' if len(valuations) < len(directions) else 'many'} valuations are specified,"
                        f" {len(valuations)} valuations with {len(directions)} for polynomials"
                    )
        elif field.name == "finite field":
            prime, iterations = field.characteristic, 1
        elif field.name == "mpc":
            prime, iterations = None, 1 if valuations == tuple() else 2

        # extra directions in qring
        if isinstance(self.ring, QuotientRing) and field.name not in ['finite field', 'Fp']:
            directions += self.ring.ideal.generators
        # extra valuations in qring
        if isinstance(self.ring, QuotientRing) and field.name == "padic":
            valuations = valuations + (field.digits, ) * len(self.ring.ideal.generators)
        elif isinstance(self.ring, QuotientRing) and field.name == "mpc":
            valuations = valuations + (0, ) * len(self.ring.ideal.generators)

        if verbose:
            print("Directions:", directions, )
            print("Valuations:", valuations)

        # if in qring, go to full ring
        if isinstance(self.ring, QuotientRing):
            self.to_full_ring()

        # handle independent set
        if indepSet == 'guess':
            if not hasattr(self, "codim_upper_bound") and directions:
                if verbose:
                    print(f"Bounding codim to {len(directions)}, given the orthogonal directions.")
                self.codim_upper_bound = min(len(directions), len(self.ring.variables))
            chose_indepSet = self.guess_indep_set(dimension_guess=dimension_guess)
        elif indepSet is None or isinstance(indepSet, int):
            indepSets = self.indepSets
            codims = set(indepSet.count(0) for indepSet in indepSets)
            mincodim_indepSets = [indepSet for indepSet in indepSets if indepSet.count(0) == min(codims)]
            if verbose:
                print("Codimensions:", codims)
                print("Number of indepSets:", len(indepSets), end=" " if len(codims) > 1 else "\n")
                if len(codims) > 1:
                    print(f"of which {len(mincodim_indepSets)} have minimal codimension.")
            chose_indepSet = mincodim_indepSets[random.randint(0, len(mincodim_indepSets) - 1) if indepSet is None else indepSet]
        elif isinstance(indepSet, tuple):
            chose_indepSet = indepSet
        else:
            raise NotImplementedError
        indepSymbols = tuple([str(symbol) for i, symbol in enumerate(self.ring.variables) if chose_indepSet[i] == 1])
        depSymbols = tuple([str(symbol)for i, symbol in enumerate(self.ring.variables) if chose_indepSet[i] == 0])
        cache_indep_set = not random_linear_slice or not indepSymbols
        if verbose:
            print("Chosen indepSet:", chose_indepSet)
            print("indepSymbols:", indepSymbols)
            print("depSymbols:", depSymbols)
            print(f"{'Guessing codim' if indepSet == 'guess' and self._dim is None else 'Codim'} {len(depSymbols)} variety in {len(chose_indepSet)}-dim space")

        # handle the base point, i.e. the values of the independent variables
        if base_point == {}:
            if random_linear_slice:
                base_point = {}
                for indepSymbol in indepSymbols:
                    affine_poly = Polynomial(field.random(), field)
                    for depSymbol in depSymbols:
                        affine_poly += Polynomial(field.random(), field) * Monomial(depSymbol)
                    base_point[indepSymbol] = affine_poly
            else:
                base_point = {indepSymbol: field.random() for indepSymbol in indepSymbols}
        else:
            base_point = {str(key): field(val) for key, val in base_point.items()}
        base_point |= {depSymbol: Polynomial(depSymbol, field) for depSymbol in depSymbols}

        # handle edge case of no dependent variables (e.g. random point in ring which is not a q-ring)
        if depSymbols == ():
            return base_point

        oSemiNumericalIdeal = self._semi_numerical_slice(field, directions, valuations, base_point, depSymbols, verbose=verbose, iteration=0)

        # print(repr(oSemiNumericalIdeal))

        for iteration in range(iterations):

            if verbose:
                print(f"\nAt iteration {iteration}")
                # print(f"base point {base_point}")
                # print(repr(oSemiNumericalIdeal), oSemiNumericalIdeal.primary_decomposition, oSemiNumericalIdeal.groebner_basis, len(oSemiNumericalIdeal.groebner_basis))

            syngular.DEGBOUND = 0

            # and oSemiNumericalIdeal.dim == -1:  # this is the ideal generated by '1'
            # check it explicitly, unless the .dim property is reverted to use grobner_basis instead of std
            if prime is None and oSemiNumericalIdeal.groebner_basis == ['1']:
                raise RootPrecisionError

            # determines dimension of original ideal in the full ring from that of the semi-numerical slice
            if iteration == 0 and oSemiNumericalIdeal.dim >= 0:
                learnt_dimension = chose_indepSet.count(1) + oSemiNumericalIdeal.dim
                original_self._observed_dims[learnt_dimension] += 1
                if verbose:
                    print(f"Observed dimension estimate: {learnt_dimension}")
            if iteration == 0 and oSemiNumericalIdeal.dim == 0 and cache_indep_set:
                if original_self._indepSets is None:
                    original_self.indepSets = [chose_indepSet]
                elif chose_indepSet not in original_self._indepSets:
                    original_self.indepSets += [chose_indepSet]

            if oSemiNumericalIdeal.dim > 0:
                if cache_indep_set:  # since we already compute a GB for oSemiNumericalIdeal we can cheaply learn some independent sets
                    slice_indep_set = dict(zip(depSymbols, oSemiNumericalIdeal.indepSet))
                    lifted_indep_set = tuple(1 if bit else slice_indep_set[str(var)] for bit, var in zip(chose_indepSet, self.ring.variables))
                    if original_self._indepSets is None:
                        original_self.indepSets = [lifted_indep_set]
                    elif lifted_indep_set not in original_self._indepSets:
                        original_self._indepSets.append(lifted_indep_set)
                raise SliceDimensionError(oSemiNumericalIdeal.dim, chose_indepSet.count(1))
            elif oSemiNumericalIdeal.dim != 0:
                raise AssertionError(f"The dimension of the semi-numerical ideal was {oSemiNumericalIdeal.dim} instead of zero: no solutions exist.")

            root_dicts = lex_groebner_solve(oSemiNumericalIdeal.groebner_basis, prime=prime)
            if verbose:
                print(f"Found {len(root_dicts)} roots: {root_dicts}")
            check_solutions(oSemiNumericalIdeal.groebner_basis, root_dicts, field)  # they may be stricter then wanted for mpc.

            try:
                if not syngular.POINT_ON_VARIETY_RANDOM_SOLUTION:
                    root_dict = root_dicts[0]
                else:
                    root_dict = random.sample(root_dicts, 1)[0]
            except (IndexError, ValueError):
                if not field.is_algebraically_closed:
                    raise RootNotInFieldError(f"Got root_dicts: {root_dicts}, for lex Groebner basis:\n{oSemiNumericalIdeal.groebner_basis}.")
                else:
                    raise IndexError(f"Got root_dicts: {root_dicts}, for lex Groebner basis:\n{oSemiNumericalIdeal.groebner_basis}.")
            # root_dict = {key: root_dict[key] for key in root_dict.keys() if key not in indepSymbols}

            for key in root_dict.keys():
                if field.name == "padic":
                    root_as_poly = Polynomial(root_dict[key], Field("finite field", field.characteristic, 1))
                    root_as_poly.field = field
                else:
                    root_as_poly = Polynomial(root_dict[key], field)
                if iteration < iterations - 1:
                    root_as_poly = root_as_poly + Polynomial(f"{(prime if prime is not None else 1)} * {key}", field)
                root_dict[key] = root_as_poly

            update_point_dict(base_point, root_dict, field)
            # print("updated point:", base_point)

            if iteration == 0 and not directions_analytic_check:
                # instead of analytically checking the directions are consistent with the ideal
                # we check they vanish numerically at the constructed point
                for direction in directions:
                    num_poly = Polynomial(direction, field).subs(base_point).subs({key: 0 for key in depSymbols}).coeffs[0]
                    # print("val:", float(abs(num_poly)))
                    if abs(num_poly) > abs(field.ε):
                        raise Exception(f"Invalid direction, {direction} was not in {self}. Numerical membership check failed.")

            if iteration < iterations - 1:
                if prime is not None:
                    valuations = [valuation - 1 for valuation in valuations]
                    valuations_at_directions = list(filter(lambda x: x[1] > 0, zip(directions, valuations)))
                else:
                    valuations_at_directions = list(zip(directions, valuations))
                if valuations_at_directions != []:
                    directions, valuations = zip(*valuations_at_directions)
                else:
                    directions, valuations = (), ()
                if verbose:
                    print("New directions, valuations:", directions, valuations)

                oSemiNumericalIdeal = self._semi_numerical_slice(field, directions, valuations, base_point, depSymbols, verbose=False, iteration=iteration + 1)

                if len(oSemiNumericalIdeal.indepSets) == 1 and numpy.all(numpy.array(oSemiNumericalIdeal.indepSets) == 0):
                    continue

                currentIndepSet = oSemiNumericalIdeal.indepSets[0]
                newIndepSymbols = tuple([symbol for i, symbol in enumerate(depSymbols) if currentIndepSet[i] == 1])

                if verbose:
                    print("New independent symbols:", newIndepSymbols)

                if newIndepSymbols != tuple():  # this happens only with padics - codimension during iterative lift may drop

                    if field.name != "padic":
                        raise Exception(f"Codimension changed while not using padics, the field was {field}. Are you sure number of valuations is correct?")

                    rand_dict = {newIndepSymbol: random.randrange(1, field.characteristic ** (field.digits - iteration)) for newIndepSymbol in newIndepSymbols}

                    update_point_dict(base_point, rand_dict, field)

                    depSymbols = tuple(symbol for symbol in depSymbols if symbol not in newIndepSymbols)

                    if depSymbols == tuple():  # no more equations to solve, terminate early
                        break

                    oSemiNumericalIdeal = self._semi_numerical_slice(field, directions, valuations, base_point, depSymbols, verbose=False, iteration=iteration + 1)

        if random_linear_slice:
            substitutions = {symbol: base_point[symbol] for symbol in depSymbols}
            for symbol in indepSymbols:
                base_point[symbol] = base_point[symbol].subs(substitutions)

        for key, val in base_point.items():
            if val not in field:
                if not isinstance(base_point[key], Polynomial):
                    raise ValueError(f"{base_point[key]} is {type(base_point[key])} instead of a Polynomial")
                assert len(base_point[key]) == 1 and base_point[key].coeffs_and_monomials[0][1] == Monomial("")
                base_point[key] = base_point[key].coeffs_and_monomials[0][0]

        return {str(key): val for key, val in base_point.items()}

    @with_other_cas_compatible_str
    def _semi_numerical_slice(self, field, directions, valuations, base_point, depSymbols, verbose=False, iteration=0):
        """Helper function for point_on_variety. Uses the values in 'base_point' to return a new ideal of lower dimension.
        The potentially perturbed slice of the origial ideal 'self'."""

        from .ideal import Ideal
        from .ring import Ring

        # on subsequent iterations, switch to an ideal of maximal codimension (potentiallty losing branch information), beacuse:
        # (floats) need to append perturbations to equations; (padics) may need to solve less equations; (finite field) iteration > 0 does not make sense, perturbation impossible.
        if iteration > 0:
            generators = list(copy(directions))
            if field.characteristic == 0:
                for i, valuation in enumerate(valuations):
                    generators[i] = str(generators[i]) + " + " + str(-field(valuation))
        else:
            generators = copy(self.generators)

        generators = [Polynomial(generator, field=field) for generator in generators]
        generators = [generator.subs(base_point, field=field) for generator in generators]
        generators = list(filter(lambda x: x != 0, generators))

        if field.characteristic == 0:
            generators = [re.sub(r"(\d)j", r"\1*I", str(generator), ) for generator in generators]
        elif field.name == "padic":
            for i, generator in enumerate(generators):
                generators[i] = generator / field.characteristic ** iteration
                generators[i]._field = Field("finite field", field.characteristic, 1)
                generators[i].coeffs = [coeff.as_tuple_from_zero[0] for coeff in generators[i].coeffs]
            generators = list(filter(lambda x: x != 0, generators))

        oZeroDimIdeal = Ideal(Ring(field.singular_notation, depSymbols, "lp"), generators)

        if verbose:
            print("Constructed semi-numerical ideal slice:")
            print(repr(oZeroDimIdeal))

        return oZeroDimIdeal


def update_point_dict(base_point_dict, new_vals_dict, field):
    for key in base_point_dict:
        if key in new_vals_dict and base_point_dict[key] == key:
            base_point_dict[key] = new_vals_dict[key]
        elif key in new_vals_dict:
            base_point_dict[key] = base_point_dict[key].subs(new_vals_dict)
        elif key in list(map(str, new_vals_dict.keys())):
            base_point_dict[key] = base_point_dict[key].subs({str(key): val for key, val in new_vals_dict.items()})
    return base_point_dict


# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #
# Univariate solvers
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #


def univariate_floating_point_solver(equation, root_dict):
    """Returns all possible solutions of 'equation' over arbitrary precision complex numbers."""
    equation = sympy.sympify(equation).subs(root_dict)
    free_symbols = list(equation.free_symbols)
    assert len(free_symbols) == 1
    symbol = free_symbols[0]
    solutions = list(map(mpmath.mpc, sympy.nroots(equation, n=300, maxsteps=500)))  # mpmath.polyroots is faster, but the parsing is more complicated
    return update_root_dict(symbol, solutions, root_dict)


def univariate_finite_field_solver(equation, root_dict, prime):
    """Returns all possible solutions of 'equation' over a finite field of cardinality 'prime'.
       If already satisfied returns True, if no solution exists returns False."""
    equation = sympy.sympify(equation).subs(root_dict)
    if isinstance(equation, sympy.core.numbers.Integer) and equation % prime == 0:
        return True
    free_symbols = list(equation.free_symbols)
    if len(free_symbols) < 1:
        return False
    if len(free_symbols) > 1:
        raise Exception("Too many free parameters.")
    symbol = free_symbols[0]
    equation = sympy.poly(equation, modulus=prime)
    if equation == 0:
        return True
    pre_factor, factors = sympy.factor_list(sympy.factor(equation, modulus=prime))
    factors = [factor[0] for factor in factors]
    if pre_factor % prime == 0:
        return True
    linear_factors = [factor for factor in factors if sympy.diff(factor, symbol) == 1]
    if linear_factors == []:
        return False
    solutions = [ModP(int(sympy.solve(factor)[0]), prime) for factor in linear_factors]
    return update_root_dict(symbol, solutions, root_dict)


def update_root_dict(symbol, solutions, root_dict):
    """Given solutions and root_dict returns updated root_dicts."""
    root_dicts = [deepcopy(root_dict)]
    root_dicts[0].update({symbol: solutions[0]})
    for solution in solutions[1:]:
        new_root_dict = deepcopy(root_dict)
        new_root_dict.update({symbol: solution})
        root_dicts.append(new_root_dict)
    return root_dicts


def lex_groebner_solve(equations, prime=None):
    """Returns the variety corresponding to a given zero dimensional ideal in lexicographic groebner basis form.
       The variety take the form of a list of dictionaries for the possible values of the variables."""
    root_dicts = [{}]
    for equation in equations:
        temp_dicts = []
        for i, root_dict in enumerate(root_dicts):
            if prime is None:
                sols = univariate_floating_point_solver(equation, root_dict)
            else:
                sols = univariate_finite_field_solver(equation, root_dict, prime)
            if sols is True:
                temp_dicts += [root_dict]
            elif sols is False:
                continue
            else:
                temp_dicts += sols
        else:
            root_dicts = temp_dicts
    return root_dicts


def check_solutions(equations, root_dicts, field):
    """Checks that all solutions in root_dicts solve the equations."""
    field = field if field.name not in ["padic", "Qp"] else Field("finite field", field.characteristic, 1)
    for root_dict in root_dicts:
        check = [Polynomial(equation, field).subs(root_dict) for equation in equations]
        assert all([len(entry) == 1 for entry in check])  # check these are elements of the field
        if not all([abs(entry.coeffs[0]) <= field.tollerance for entry in check]):
            if field.characteristic == 0:
                raise RootPrecisionError
            else:
                raise AssertionError
