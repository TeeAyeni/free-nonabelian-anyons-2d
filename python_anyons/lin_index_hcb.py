def linear_index_hcb(LC, LinConfigs):
    """Return 1-based index of LC within LinConfigs list."""
    # LinConfigs is a list of tuples
    try:
        return LinConfigs.index(tuple(LC)) + 1
    except ValueError:
        raise ValueError('Configuration not found')
