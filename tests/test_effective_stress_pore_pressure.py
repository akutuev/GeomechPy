import math

import pytest

from geomechpy.effective_stress_pore_pressure import EffectiveStressPorePressure

TOLERANCE = 1e-6


class TestEffectiveStressBowers:
    def test_known_value(self) -> None:
        result = EffectiveStressPorePressure.calculate_effective_stress_bowers(
            compressional_velocity_ft_per_s=8000.0,
            mudline_velocity_ft_per_s=5000.0,
            bowers_coefficient_a=9.2,
            bowers_exponent_b=0.724,
        )
        assert result == pytest.approx(2961.1131992703317, rel=TOLERANCE)

    def test_velocity_equal_to_mudline_gives_zero_stress(self) -> None:
        result = EffectiveStressPorePressure.calculate_effective_stress_bowers(
            compressional_velocity_ft_per_s=5000.0,
            mudline_velocity_ft_per_s=5000.0,
            bowers_coefficient_a=9.2,
            bowers_exponent_b=0.724,
        )
        assert result == pytest.approx(0.0, abs=TOLERANCE)

    def test_array_matches_scalar(self) -> None:
        velocity_values_ft_per_s = [6000.0, 8000.0, 10000.0]
        result = EffectiveStressPorePressure.calculate_effective_stress_bowers_array(
            compressional_velocity_ft_per_s=velocity_values_ft_per_s,
            mudline_velocity_ft_per_s=5000.0,
            bowers_coefficient_a=9.2,
            bowers_exponent_b=0.724,
        )
        for velocity_value, array_value in zip(velocity_values_ft_per_s, result):
            scalar_value = EffectiveStressPorePressure.calculate_effective_stress_bowers(
                compressional_velocity_ft_per_s=velocity_value,
                mudline_velocity_ft_per_s=5000.0,
                bowers_coefficient_a=9.2,
                bowers_exponent_b=0.724,
            )
            assert array_value == pytest.approx(scalar_value, rel=TOLERANCE)


class TestEffectiveStressEatonResistivity:
    def test_known_value(self) -> None:
        result = EffectiveStressPorePressure.calculate_effective_stress_eaton_resistivity(
            observed_resistivity_ohm_m=1.0,
            normal_resistivity_ohm_m=2.0,
            normal_effective_vertical_stress_psi=5000.0,
        )
        assert result == pytest.approx(2176.3764082403104, rel=TOLERANCE)

    def test_observed_equal_to_normal_returns_normal_stress(self) -> None:
        result = EffectiveStressPorePressure.calculate_effective_stress_eaton_resistivity(
            observed_resistivity_ohm_m=2.0,
            normal_resistivity_ohm_m=2.0,
            normal_effective_vertical_stress_psi=5000.0,
        )
        assert result == pytest.approx(5000.0, rel=TOLERANCE)

    def test_array_matches_scalar(self) -> None:
        result = EffectiveStressPorePressure.calculate_effective_stress_eaton_resistivity_array(
            observed_resistivity_ohm_m=[1.0, 2.0],
            normal_resistivity_ohm_m=[2.0, 2.0],
            normal_effective_vertical_stress_psi=[5000.0, 5000.0],
        )
        assert result == pytest.approx([2176.3764082403104, 5000.0], rel=TOLERANCE)


class TestEffectiveStressEatonSonic:
    def test_known_value(self) -> None:
        result = EffectiveStressPorePressure.calculate_effective_stress_eaton_sonic(
            observed_sonic_slowness_us_per_ft=100.0,
            normal_sonic_slowness_us_per_ft=80.0,
            normal_effective_vertical_stress_psi=5000.0,
        )
        assert result == pytest.approx(2560.0, rel=TOLERANCE)

    def test_observed_equal_to_normal_returns_normal_stress(self) -> None:
        result = EffectiveStressPorePressure.calculate_effective_stress_eaton_sonic(
            observed_sonic_slowness_us_per_ft=90.0,
            normal_sonic_slowness_us_per_ft=90.0,
            normal_effective_vertical_stress_psi=5000.0,
        )
        assert result == pytest.approx(5000.0, rel=TOLERANCE)

    def test_array_matches_scalar(self) -> None:
        result = EffectiveStressPorePressure.calculate_effective_stress_eaton_sonic_array(
            observed_sonic_slowness_us_per_ft=[100.0, 90.0],
            normal_sonic_slowness_us_per_ft=[80.0, 90.0],
            normal_effective_vertical_stress_psi=[5000.0, 5000.0],
        )
        assert result == pytest.approx([2560.0, 5000.0], rel=TOLERANCE)


class TestEffectiveStressTraugott:
    def test_known_value(self) -> None:
        result = EffectiveStressPorePressure.calculate_effective_stress_traugott(
            observed_porosity_fraction=0.2,
            normal_porosity_fraction=0.1,
            normal_effective_vertical_stress_psi=5000.0,
        )
        assert result == pytest.approx(2615.960191922053, rel=TOLERANCE)

    def test_observed_equal_to_normal_returns_normal_stress(self) -> None:
        result = EffectiveStressPorePressure.calculate_effective_stress_traugott(
            observed_porosity_fraction=0.15,
            normal_porosity_fraction=0.15,
            normal_effective_vertical_stress_psi=5000.0,
        )
        assert result == pytest.approx(5000.0, rel=TOLERANCE)

    def test_array_matches_scalar(self) -> None:
        result = EffectiveStressPorePressure.calculate_effective_stress_traugott_array(
            observed_porosity_fraction=[0.2, 0.15],
            normal_porosity_fraction=[0.1, 0.15],
            normal_effective_vertical_stress_psi=[5000.0, 5000.0],
        )
        assert result == pytest.approx([2615.960191922053, 5000.0], rel=TOLERANCE)


class TestEffectiveStressDutta:
    def test_known_value(self) -> None:
        result = EffectiveStressPorePressure.calculate_effective_stress_dutta(
            porosity_fraction=0.2,
            reference_effective_vertical_stress_psi=100.0,
            dutta_exponent_beta=0.5,
        )
        assert result == pytest.approx(164.87212707001282, rel=TOLERANCE)

    def test_zero_porosity_returns_reference_stress(self) -> None:
        result = EffectiveStressPorePressure.calculate_effective_stress_dutta(
            porosity_fraction=0.0,
            reference_effective_vertical_stress_psi=100.0,
            dutta_exponent_beta=0.5,
        )
        assert result == pytest.approx(100.0, rel=TOLERANCE)

    def test_array_matches_scalar(self) -> None:
        result = EffectiveStressPorePressure.calculate_effective_stress_dutta_array(
            porosity_fraction=[0.0, 0.2],
            reference_effective_vertical_stress_psi=100.0,
            dutta_exponent_beta=0.5,
        )
        assert result == pytest.approx([100.0, 164.87212707001282], rel=TOLERANCE)


class TestNormalCompactionTrends:
    def test_resistivity_at_surface_equals_surface_value(self) -> None:
        result = EffectiveStressPorePressure.calculate_normal_compaction_trend_resistivity(
            tvd=0.0,
            surface_resistivity_ohm_m=1.0,
            resistivity_compaction_coefficient_per_ft=0.0002,
        )
        assert result == pytest.approx(1.0, rel=TOLERANCE)

    def test_resistivity_known_value(self) -> None:
        result = EffectiveStressPorePressure.calculate_normal_compaction_trend_resistivity(
            tvd=5000.0,
            surface_resistivity_ohm_m=1.0,
            resistivity_compaction_coefficient_per_ft=0.0002,
        )
        assert result == pytest.approx(math.e, rel=TOLERANCE)

    def test_sonic_slowness_at_surface_equals_mudline_value(self) -> None:
        result = EffectiveStressPorePressure.calculate_normal_compaction_trend_sonic_slowness(
            tvd=0.0,
            matrix_sonic_slowness_us_per_ft=50.0,
            mudline_sonic_slowness_us_per_ft=200.0,
            sonic_compaction_coefficient_per_ft=0.0003,
        )
        assert result == pytest.approx(200.0, rel=TOLERANCE)

    def test_sonic_slowness_known_value(self) -> None:
        result = EffectiveStressPorePressure.calculate_normal_compaction_trend_sonic_slowness(
            tvd=5000.0,
            matrix_sonic_slowness_us_per_ft=50.0,
            mudline_sonic_slowness_us_per_ft=200.0,
            sonic_compaction_coefficient_per_ft=0.0003,
        )
        assert result == pytest.approx(83.46952402226448, rel=TOLERANCE)

    def test_porosity_at_surface_equals_surface_value(self) -> None:
        result = EffectiveStressPorePressure.calculate_normal_compaction_trend_porosity(
            tvd=0.0,
            surface_porosity_fraction=0.4,
            porosity_compaction_coefficient_per_ft=0.0004,
        )
        assert result == pytest.approx(0.4, rel=TOLERANCE)

    def test_porosity_known_value(self) -> None:
        result = EffectiveStressPorePressure.calculate_normal_compaction_trend_porosity(
            tvd=5000.0,
            surface_porosity_fraction=0.4,
            porosity_compaction_coefficient_per_ft=0.0004,
        )
        assert result == pytest.approx(0.054134113294645084, rel=TOLERANCE)

    def test_trend_arrays_match_scalar(self) -> None:
        depth_values_ft = [0.0, 5000.0]
        resistivity_result = EffectiveStressPorePressure.calculate_normal_compaction_trend_resistivity_array(
            tvd=depth_values_ft,
            surface_resistivity_ohm_m=1.0,
            resistivity_compaction_coefficient_per_ft=0.0002,
        )
        sonic_result = EffectiveStressPorePressure.calculate_normal_compaction_trend_sonic_slowness_array(
            tvd=depth_values_ft,
            matrix_sonic_slowness_us_per_ft=50.0,
            mudline_sonic_slowness_us_per_ft=200.0,
            sonic_compaction_coefficient_per_ft=0.0003,
        )
        porosity_result = EffectiveStressPorePressure.calculate_normal_compaction_trend_porosity_array(
            tvd=depth_values_ft,
            surface_porosity_fraction=0.4,
            porosity_compaction_coefficient_per_ft=0.0004,
        )
        assert resistivity_result == pytest.approx([1.0, math.e], rel=TOLERANCE)
        assert sonic_result == pytest.approx([200.0, 83.46952402226448], rel=TOLERANCE)
        assert porosity_result == pytest.approx([0.4, 0.054134113294645084], rel=TOLERANCE)


class TestPorePressureFromEffectiveStress:
    def test_terzaghi_relation(self) -> None:
        result = EffectiveStressPorePressure.calculate_pore_pressure_from_effective_stress(
            overburden_stress_psi=10000.0,
            effective_vertical_stress_psi=6000.0,
        )
        assert result == pytest.approx(4000.0, rel=TOLERANCE)

    def test_array_matches_scalar(self) -> None:
        result = EffectiveStressPorePressure.calculate_pore_pressure_from_effective_stress_array(
            overburden_stress_psi=[10000.0, 12000.0],
            effective_vertical_stress_psi=[6000.0, 7000.0],
        )
        assert result == pytest.approx([4000.0, 5000.0], rel=TOLERANCE)
