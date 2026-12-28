# ElectricDriveDemoComponents

Building blocks for permanent-magnet motor drives in [Dyad](https://help.juliahub.com/dyad):
a d/q motor, an averaged inverter with losses, field-oriented control, field weakening and
the mechanical parts that usually follow the shaft.

The library is made for system models: how a drive behaves inside an actuator or a vehicle,
over seconds or minutes. The inverter is averaged over each switching period, so the solver
doesn't have to resolve the PWM.

## What's inside

Parts are in `ElectricDriveDemoComponents.Components`, and the `DQPort` connector is in
`ElectricDriveDemoComponents.Interfaces`.

| Component | Purpose |
|---|---|
| `PMSM` | Permanent-magnet synchronous motor, surface or interior magnets, with optional iron loss |
| `AveragedInverter` | Three-phase inverter with a voltage limit and an `IGBT`, `SiC` or lossless loss model |
| `CurrentReference` | Torque request to d/q currents: least current per torque, then field weakening, within current, voltage and power limits |
| `FieldWeakeningReference` | Field weakening for surface-magnet motors, which normally run with `i_d = 0`. Plain algebra, so it suits code generation |
| `DQCurrentController` | Continuous d/q current controller with decoupling, a circular voltage limit and anti-windup |
| `DigitalDQCurrentController` | The same controller sampled every `Ts`, with a one-sample computing delay. `DiscreteDQCurrentController` is the clocked core |
| `CurrentControlledPMSM` | Motor, inverter and current controller connected, with d/q current references as inputs |
| `PMSMDrive` | `CurrentReference` and `CurrentControlledPMSM` connected into a torque-controlled drive |
| `Clarke`, `InverseClarke`, `Park`, `InversePark` | Reference-frame transforms |
| `DQCurrentSensor`, `DQVoltageSource`, `DQPort` | Measurement, source and connector in the d/q frame |
| `LossyGear` | Gear with the same efficiency in both power directions |
| `LeadScrewDriveTrain`, `Friction` | Gearbox, lead screw and carriage, with selectable friction laws |

## Conventions

- Voltages and currents are **peak phase values** (amplitude-invariant transforms). Power is
  `1.5*(v_d*i_d + v_q*i_q)`.
- The magnet flux lies on the d axis. Field weakening uses negative `i_d`.
- Positive `i_q` gives positive torque on the shaft.
- The phase-voltage limit is `m_max*v_dc/sqrt(3)`, with `m_max = 0.95` by default.

## A first model

```dyad
component MyDrive
  battery_voltage = BlockComponents.Sources.Constant(k = 270)
  battery = ElectricalComponents.Analog.Sources.VoltageSource()
  ground = ElectricalComponents.Analog.Basic.Ground()
  torque = BlockComponents.Sources.Step(height = 3.5, start_time = 0.01)
  drive = ElectricDriveDemoComponents.Components.PMSMDrive(
    i_max = 40, w_bw = 2 * pi * 1000, J = 2e-4,
    p = 4, Rs = 0.2, Ld = 0.5e-3, Lq = 0.5e-3, psi_m = 0.052)
  load = RotationalComponents.Components.Inertia(J = 1e-3)
  fixed = RotationalComponents.Components.Fixed()
relations
  initial load.phi = 0
  initial load.w = 0
  connect(battery_voltage.y, battery.V)
  connect(battery.p, drive.dc_p)
  connect(battery.n, drive.dc_n, ground.g)
  connect(torque.y, drive.tau_ref)
  connect(drive.shaft, load.spline_a)
  connect(drive.housing, fixed.spline)
end
```

This is `Examples.FirstDrive` in the library. Run it with:

```julia
using ElectricDriveDemoComponents
ElectricDriveDemoComponents.Examples.FirstDriveTransient()
```

The drive has no loss until you choose a loss model. To add one, pass your device data, for
example:

```dyad
inverter_loss = ElectricDriveDemoComponents.Components.InverterLossModel.SiC(
  R_on = 2.5e-3, E_sw = 3.0e-5, V_ref = 400.0, f_sw = 5000.0)
```

`Examples.FrictionCurves` compares the friction laws.

## Tests

`PMSM` is compared with the open-source simulator
[motulator](https://github.com/Aalto-Electric-Drives/motulator) (MIT license), for a voltage
step on its published 2.2 kW interior-magnet motor. The largest difference is below 1e-6 A.

The other tests check that the equations are implemented correctly: limits, power and energy
balances, and steady states. None of this is a comparison with a measured drive.

## Limits

Not included: PWM ripple, dead time, overmodulation, magnetic saturation, temperature
effects and sensor errors. Motor, device and mechanical data have no defaults, so take them
from a datasheet or a measurement. A model that contains `DigitalDQCurrentController` can't
be linearized; use the continuous controller for that.

## Develop

Needs Dyad 3.6. Edit only the files in `dyad/`; `generated/` is compiler output.

```sh
dyad compile .
julia +dyad-3.6.0 --project=. -e 'using Pkg; Pkg.test()'
```

`GROUP=Generated`, `Reference`, `Physics` or `Examples` runs one part of the tests.
`test/reference/pmsm_voltage_step.py` regenerates the motulator data.

`LeadScrewDriveTrain` and `Friction` come from
[LinearActuatorSystem](https://github.com/DyadLang/LinearActuatorSystem).
