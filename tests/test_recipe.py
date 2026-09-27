from sic_pvt.recipe import Recipe, recipe_alternatives


def test_current_recipe_exponential_fit():
    recipe = Recipe.from_current_yaml("data/recipe_current.yaml")
    fit = recipe.fit_exponential()
    assert abs(fit.A_torr - 567.89) < 0.05
    assert abs(fit.tau_min - 25.4301) < 0.005
    assert abs(fit.r2_log - 0.999249) < 1e-6


def test_recipe_alternatives_share_comparison_endpoint():
    current = Recipe.from_current_yaml("data/recipe_current.yaml")
    alternatives = recipe_alternatives(current)
    endpoints = {name: recipe.pressure_torr[-1] for name, recipe in alternatives.items() if name != "slow_5h"}
    assert all(abs(p - 2.0) < 1e-12 for p in endpoints.values())
