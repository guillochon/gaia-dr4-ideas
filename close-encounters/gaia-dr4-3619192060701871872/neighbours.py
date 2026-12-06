"""Stars near the target in 3D (possible companions / perturbers): DR4 sources within
3 deg on the sky (~2.6 pc projected at 49 pc) with parallax within 3 mas (~7 pc in depth)."""
from fetch import query, HERE
t = query(
    "SELECT source_id, ra, dec, parallax, parallax_error, pmra, pmdec, radial_velocity, radial_velocity_error,"
    " phot_g_mean_mag, bp_rp, ruwe, DISTANCE(207.85728393224477, -7.5436036993531115, ra, dec) AS sep_deg"
    " FROM gaiadr4.gaia_source WHERE 1 = CONTAINS(POINT(ra, dec), CIRCLE(207.85728393224477, -7.5436036993531115, 3))"
    " AND parallax BETWEEN 17.3 AND 23.3 ORDER BY sep_deg")
t.write(HERE / "neighbours.ecsv", format="ascii.ecsv", overwrite=True)
t.pprint_all()
