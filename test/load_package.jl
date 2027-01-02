# Load the package with the caller's actual backend settings.
import Amalthea
if get(ENV, "AMALTHEA_USE_RUST_STEPPER", "") == "1"
    Amalthea.RK45._callbacks_ready() || error("Legacy stepper callbacks missing after import")
end
