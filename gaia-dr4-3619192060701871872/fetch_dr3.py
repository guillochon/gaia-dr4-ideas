"""DR3 counterpart(s) of the star via gaiadr4.dr3_neighbourhood, for comparison."""
from astropy.table import Table
from fetch import query, HERE, SOURCE_ID

nb = query(f"SELECT * FROM gaiadr4.dr3_neighbourhood WHERE source_id = {SOURCE_ID}")
nb.write(HERE / "dr3_neighbourhood.ecsv", format="ascii.ecsv", overwrite=True)
print(nb)
ids = ",".join(str(i) for i in nb["dr3_source_id"])
t = query(
    "SELECT source_id, ra, dec, parallax, parallax_error, pmra, pmra_error, pmdec, pmdec_error,"
    " radial_velocity, radial_velocity_error, rv_nb_transits, ruwe, phot_g_mean_mag"
    f" FROM gaiadr3.gaia_source WHERE source_id IN ({ids})"
)
t.write(HERE / "gaia_dr3_counterpart.ecsv", format="ascii.ecsv", overwrite=True)
t.pprint_all()
