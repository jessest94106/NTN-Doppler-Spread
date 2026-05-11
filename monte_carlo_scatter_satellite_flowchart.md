# Monte Carlo Scatter Satellite Flowchart

```mermaid
flowchart TD
    A["Start"] --> B["Define constants and scenario"]
    B --> C["Compute PPP scatterer volume and mean count"]
    C --> D["Compute circular orbit parameters"]
    D --> E["Find satellite state at target elevation"]
    E --> F["Convert satellite position/velocity to local coordinates"]
    F --> G["Compute LoS Doppler and V_r / V_p decomposition"]
    G --> H["Compute Eq. 20/21 Doppler offset bounds"]
    H --> I["Generate one PPP scatterer realization"]
    I --> J["Ray-trace scatterer Doppler offsets"]
    J --> K["Run Monte Carlo scatterer drops"]
    K --> L["Compute B_D for each drop"]

    L --> M["Fig. 1: local 3D scatterer geometry"]
    M --> M1["Plot scatterers colored by Doppler offset"]
    M1 --> M2["Plot LoS direction"]
    M2 --> M3["Plot 3D V, V_r, V_p arrows"]

    L --> N["Fig. 4: overlapped 2D distributions"]
    N --> N1["Evaluate elevations 0, 40, 90 deg"]
    N1 --> N2["Compute Doppler offsets for each elevation"]
    N2 --> N3["Plot solid histogram profiles"]
    N3 --> N4["Overlay Eq. 20/21 bounds"]

    L --> O["Single-elevation Doppler distribution"]
    O --> O1["Plot scatterer offset histogram"]
    O1 --> O2["Overlay Eq. 20/21 bounds"]
    O2 --> O3["Overlay observed min/max"]

    L --> P["Monte Carlo B_D plots"]
    P --> P1["Plot B_D per drop"]
    P1 --> P2["Plot B_D distribution"]
    P2 --> P3["Overlay Eq. 22 bound"]

    P3 --> Q["End"]
```
