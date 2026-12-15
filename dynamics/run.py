"""Reproduce the orbital screen, local refits, and signal-injection diagnostics."""

import after_arc
import check_orbit
import controls
import plot
import population
import rh120
import validate
import xy20
import xy20_arc

if __name__ == "__main__":
    population.run()
    rh120.run()
    check_orbit.run()
    validate.run()
    after_arc.postarc()
    xy20.run()
    xy20_arc.run()
    controls.run()
    plot.run()
