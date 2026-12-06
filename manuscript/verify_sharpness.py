import argparse
from collections import Counter
from fractions import Fraction
import itertools
import json
from pathlib import Path
import re

import sympy


def dihedral(rotation_order):
    elements = list(itertools.product(range(rotation_order), range(2)))

    def multiply(left, right):
        return ((left[0] + (-1) ** left[1] * right[0]) % rotation_order,
                left[1] ^ right[1])

    return elements, multiply


def quaternion(parameter):
    elements = list(itertools.product(range(2 * parameter), range(2)))

    def multiply(left, right):
        rotation = left[0] + (-1) ** left[1] * right[0] + parameter * left[1] * right[1]
        return rotation % (2 * parameter), left[1] ^ right[1]

    return elements, multiply


def extraspecial(rank):
    elements = list(itertools.product(range(2 ** rank), range(2 ** rank), range(2)))

    def multiply(left, right):
        cross = (left[1] & right[0]).bit_count() % 2
        return left[0] ^ right[0], left[1] ^ right[1], left[2] ^ right[2] ^ cross

    return elements, multiply


def triangular(unital):
    if unital:
        elements = list(itertools.product(range(2), repeat=3))

        def multiply(left, right):
            return (left[0] * right[0],
                    (left[0] * right[1] + left[1] * right[2]) % 2,
                    left[2] * right[2])
    else:
        elements = list(itertools.product(range(2), repeat=2))

        def multiply(left, right):
            return left[0] * right[0], left[0] * right[1]

    return elements, multiply


def opposite(structure):
    elements, multiplication = structure
    return elements, lambda left, right: multiplication(right, left)


def central_product(structure, multiplier, ring=False):
    original_elements, original_multiply = structure
    elements = list(itertools.product(original_elements, range(multiplier)))

    def multiply(left, right):
        central = left[1] * right[1] if ring else left[1] + right[1]
        return original_multiply(left[0], right[0]), central % multiplier

    return elements, multiply


def clique_energy(sizes):
    return sum(2 * (size - 1) * (size - 2) for size in sizes)


def order_four_classification():
    def table_from_basis(coefficients):
        def multiply(left, right):
            result = 0
            for left_bit in range(2):
                for right_bit in range(2):
                    if left & (1 << left_bit) and right & (1 << right_bit):
                        result ^= coefficients[2 * left_bit + right_bit]
            return result

        return tuple(tuple(multiply(left, right) for right in range(4)) for left in range(4))

    def canonical(table):
        transformed = []
        for image_first, image_second in itertools.permutations((1, 2, 3), 2):
            mapping = (0, image_first, image_second, image_first ^ image_second)
            inverse = tuple(mapping.index(value) for value in range(4))
            transformed.append(tuple(mapping[table[inverse[left]][inverse[right]]]
                                     for left in range(4) for right in range(4)))
        return min(transformed)

    associative_count = 0
    noncommutative_count = 0
    classes = set()
    for coefficients in itertools.product(range(4), repeat=4):
        table = table_from_basis(coefficients)
        if not all(table[table[left][middle]][right] == table[left][table[middle][right]]
                   for left, middle, right in itertools.product(range(4), repeat=3)):
            continue
        associative_count += 1
        if table[1][2] == table[2][1]:
            continue
        noncommutative_count += 1
        classes.add(canonical(table))
    expected = {canonical(table_from_basis(coefficients))
                for coefficients in ((1, 2, 0, 0), (1, 0, 2, 0))}
    assert classes == expected and len(classes) == 2
    return {'additive_group': 'F2^2', 'bilinear_multiplications': 256,
            'associative_multiplications': associative_count,
            'noncommutative_multiplications': noncommutative_count,
            'noncommutative_isomorphism_classes': len(classes),
            'models': ['R4', 'R4-opposite']}


def inspect_structure(name, structure, expected_energy, expected_components=None):
    elements, multiplication = structure
    commuting = [[multiplication(left, right) == multiplication(right, left)
                  for right in elements] for left in elements]
    central = [index for index, row in enumerate(commuting) if all(row)]
    noncentral = [index for index in range(len(elements)) if index not in central]
    vertex_count, center_size = len(noncentral), len(central)
    adjacency = sympy.Matrix([
        [int(left != right and commuting[left][right]) for right in noncentral]
        for left in noncentral])
    degrees = [sum(adjacency.row(index)) for index in range(vertex_count)]
    cn_matrix = adjacency ** 2 - sympy.diag(*degrees)
    assert cn_matrix.trace() == 0
    spectral_parameter = sympy.Symbol('lambda')
    characteristic = cn_matrix.charpoly(spectral_parameter).as_expr()
    coefficient, factors = sympy.factor_list(characteristic, spectral_parameter)
    spectrum = Counter()
    for factor, multiplicity in factors:
        polynomial = sympy.Poly(factor, spectral_parameter)
        assert polynomial.degree() == 1, (name, factor)
        eigenvalue = -polynomial.nth(0) / polynomial.nth(1)
        assert eigenvalue.is_Integer
        spectrum[int(eigenvalue)] += int(multiplicity)
    assert coefficient == 1
    energy = sum(abs(eigenvalue) * multiplicity for eigenvalue, multiplicity in spectrum.items())
    assert sum(spectrum.values()) == vertex_count
    assert energy == expected_energy, (name, energy, expected_energy)
    unseen = set(range(vertex_count))
    component_sizes = []
    components_are_cliques = True
    while unseen:
        initial = unseen.pop()
        component, frontier = {initial}, [initial]
        while frontier:
            current = frontier.pop()
            neighbors = {index for index in unseen if adjacency[current, index]}
            unseen -= neighbors
            component |= neighbors
            frontier.extend(neighbors)
        component_sizes.append(len(component))
        components_are_cliques &= all(adjacency[left, right] for left in component
                                     for right in component if left != right)
    component_sizes.sort()
    if expected_components is not None:
        assert components_are_cliques and component_sizes == sorted(expected_components), name
    bound = vertex_count * (vertex_count - center_size - 2)
    assert energy <= bound
    if name.startswith('group:'):
        assert energy < bound
    elif bound == energy:
        assert len(elements) == 4
    return {
        'name': name, 'order': len(elements), 'n': vertex_count, 'z': center_size,
        'edges': int(sum(degrees) // 2), 'energy': int(energy), 'bound': bound,
        'ratio': str(Fraction(energy, bound)) if bound else None,
        'spectrum': {str(value): count for value, count in sorted(spectrum.items())},
        'degree_multiplicities': {str(value): count for value, count in sorted(Counter(degrees).items())},
        'component_sizes': component_sizes, 'components_are_cliques': bool(components_are_cliques),
        'centralizer_index_two': all(2 * (degree + center_size + 1) == len(elements) for degree in degrees),
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--output', type=Path, default=Path(__file__).with_name('checks.json'))
    arguments = parser.parse_args()
    results = []
    for multiplier in range(1, 7):
        sizes = [2 * multiplier] * 3
        results.append(inspect_structure(
            f'group:D8xC{multiplier}', central_product(dihedral(4), multiplier),
            clique_energy(sizes), sizes))
    for multiplier in range(1, 5):
        sizes = [2 * multiplier] * 3
        results.append(inspect_structure(
            f'group:Q8xC{multiplier}', central_product(quaternion(2), multiplier),
            clique_energy(sizes), sizes))
    for parameter in range(3, 15):
        sizes = [parameter - 1] + [1] * parameter if parameter % 2 else [parameter - 2] + [2] * (parameter // 2)
        results.append(inspect_structure(
            f'group:D{2 * parameter}', dihedral(parameter), clique_energy(sizes), sizes))
    for parameter in range(2, 9):
        sizes = [2 * parameter - 2] + [2] * parameter
        results.append(inspect_structure(
            f'group:Q{4 * parameter}', quaternion(parameter), clique_energy(sizes), sizes))
    for rank in range(1, 4):
        power = 2 ** rank
        degree = power ** 2 - 3
        negative_multiplicity = (power ** 2 - power - 2) // 2
        expected = 2 * (degree * (degree - 1) + negative_multiplicity * (2 * power + 4))
        results.append(inspect_structure(f'group:extraspecial-rank-{rank}', extraspecial(rank), expected))
    for multiplier in (2, 3):
        base_degree = 13
        degree = multiplier * (base_degree + 1) - 1
        adjacency_spectrum = {base_degree: 1, 3: 9, -5: 5, -1: 15}
        expected = sum(count * abs((multiplier * (value + 1) - 1) ** 2 - degree)
                       for value, count in adjacency_spectrum.items())
        expected += 30 * (multiplier - 1) * abs(1 - degree)
        results.append(inspect_structure(
            f'group:extraspecial-rank-2xC{multiplier}',
            central_product(extraspecial(2), multiplier), expected))
    for multiplier in range(1, 7):
        sizes = [2 * multiplier] * 3
        results.append(inspect_structure(
            f'ring:UT2F2xZmod{multiplier}', central_product(triangular(True), multiplier, ring=True),
            clique_energy(sizes), sizes))
    for multiplier in range(1, 7):
        sizes = [multiplier] * 3
        results.append(inspect_structure(
            f'ring:R4xZmod{multiplier}', central_product(triangular(False), multiplier, ring=True),
            clique_energy(sizes), sizes))
    results.append(inspect_structure('ring:R4-opposite', opposite(triangular(False)), 0, [1, 1, 1]))
    for multiplier in range(1, 6):
        sizes = [2 * multiplier] + [multiplier] * 3
        result = inspect_structure(
            f'group:S3xC{multiplier}', central_product(dihedral(3), multiplier),
            clique_energy(sizes), sizes)
        assert result['energy'] == 14 * multiplier ** 2 - 30 * multiplier + 16
        results.append(result)
    uniform_checks = 0
    for result in results:
        match = re.search(r'x(?:C|Zmod)([0-9]+)$', result['name'])
        if match is None or int(match.group(1)) < 2:
            continue
        multiplier = int(match.group(1))
        limit = Fraction(7, 10) if result['name'].startswith('group:S3x') else Fraction(1)
        ratio = Fraction(result['energy'], result['bound'])
        assert limit * (1 - Fraction(1, multiplier)) * (1 - Fraction(2, multiplier)) <= ratio <= limit
        assert 0 <= limit - ratio <= Fraction(3, multiplier)
        uniform_checks += 1
    output = {
        'schema_version': 1, 'arithmetic': 'integer characteristic polynomials and exact rational ratios',
        'matrix_definition': 'CN=A^2-D, with every eigenvalue counted and zero diagonal',
        'case_count': len(results), 'sympy_version': sympy.__version__, 'cases': results,
        'order_four_classification': order_four_classification(),
        'uniform_enlargement_inequality_cases': uniform_checks,
        'scope': 'Finite cases verify the displayed spectra and examples; the universal statements have written proofs in note.pdf.',
    }
    arguments.output.write_text(json.dumps(output, indent=2) + '\n')
    print(json.dumps({'case_count': len(results), 'output': str(arguments.output),
                      'largest_group_order': max(result['order'] for result in results if result['name'].startswith('group:'))}))


if __name__ == '__main__':
    main()
