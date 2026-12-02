"""
Manages pipette and tip rack selection, creation, and configuration.
"""

import logging
import math
from copy import deepcopy
from statistics import median

from ....models import Pipette, TipRack, Well
from ...equipment import DEFAULT_PIPETTES, DEFAULT_TIPRACKS

logger = logging.getLogger(__name__)


class PipetteManager:
    """
    Manages pipette selection, tip rack creation, and related functionality.
    """

    def __init__(self, session):
        """
        Initialize with a reference to the parent session.

        Parameters
        ----------
        session: BaseSession
            The parent session object
        """
        self.session = session

        catalogue = getattr(session, "equipment_catalogue", None)
        self.pipettes_available = ([deepcopy(item) for item in catalogue["pipettes"] if item["enabled"]]
                                   if isinstance(catalogue, dict) else deepcopy(DEFAULT_PIPETTES))
        self.tipracks_available = ({item["name"]: deepcopy(item) for item in catalogue["tipracks"] if item["enabled"]}
                                  if isinstance(catalogue, dict) else deepcopy(DEFAULT_TIPRACKS))

    def tiprack_for_pipette(self, pipette):
        allowed = pipette.get("tipracks", list(self.tipracks_available))
        racks = [(name, data) for name, data in self.tipracks_available.items()
                 if name in allowed and data["maxvolume"] >= pipette["maxvolume"]]
        if not racks:
            raise ValueError(f"No enabled compatible tip rack for {pipette['labware']}.")
        return min(racks, key=lambda pair: pair[1]["maxvolume"])[0]

    def get_tip_rack_type(self, rounded_volumes: list) -> str:
        """Select an enabled rack compatible with the selected single-channel pipette."""
        if isinstance(getattr(self.session, "equipment_catalogue", None), dict):
            return self.tiprack_for_pipette(self.get_pipette_type(rounded_volumes))
        # Preserve the public helper's bundled-default behaviour for old callers.
        target = median(rounded_volumes) if rounded_volumes else 300
        racks = sorted(self.tipracks_available, key=lambda key: self.tipracks_available[key]["maxvolume"])
        if not racks:
            raise ValueError("No enabled tip racks are available.")
        return next((name for name in racks if self.tipracks_available[name]["maxvolume"] >= target), racks[-1])

    def get_pipette_type(self, rounded_volumes: list, channel_type: str = "single") -> dict:
        """Choose a configured candidate that covers the smallest transfer, then minimise transfers."""
        compatible = [item for item in self.pipettes_available if item["type"] == channel_type]
        if not compatible:
            raise ValueError(f"No enabled {channel_type}-channel pipette is available.")
        if not rounded_volumes:
            return next((item for item in compatible if item["maxvolume"] == 300), compatible[0])
        smallest = min(volume for volume in rounded_volumes if volume > 0)
        compatible = [item for item in compatible if item["minvolume"] <= smallest]
        if not compatible:
            raise ValueError(f"Transfers down to {smallest} µL are below the enabled pipettes' minimum volumes.")
        typical = median(rounded_volumes)
        return min(compatible, key=lambda item: (
            self.get_number_transfers(item["maxvolume"], rounded_volumes),
            abs(item["maxvolume"] - typical),
        ))

    def get_number_transfers(self, pipette_volume: int, rounded_volumes: list) -> int:
        """
        Gets the number of transfers required for transferring
        a list of rounded volumes.

        Parameters
        ----------
        pipette_volume: int
            The pipette's maximum transfer volume (uL)
        rounded_volumes: list
            The list of rounded volumes that need to be transferred

        Returns
        -------
        number_transfers: int
            The number of transfers required for the pipette type used
        """
        try:
            number_transfers = 0

            for volume in rounded_volumes:
                if volume <= pipette_volume:
                    # Can transfer in a single operation
                    number_transfers += 1
                else:
                    # Need multiple transfers
                    transfers_needed = math.ceil(volume / pipette_volume)
                    number_transfers += transfers_needed

            return number_transfers

        except Exception as e:
            logger.error(f"Error calculating number of transfers: {str(e)}")
            return len(rounded_volumes)  # Default to one transfer per volume

    def create_pipette_model(self):
        """
        Create a pipette object in the database.

        Returns
        -------
        pipette_obj: Pipette
            The created pipette object
        """
        try:
            if not hasattr(self.session, "pipettetype"):
                logger.error("No pipette type selected for this session")
                return None

            pipette_obj = Pipette()
            pipette_obj.otsession_id = self.session.otsessionobj
            pipette_obj.position = self.session.pipettetype["position"]
            pipette_obj.maxvolume = self.session.pipettetype["maxvolume"]
            pipette_obj.type = self.session.pipettetype["type"]
            pipette_obj.name = f"{self.session.pipettetype['position']}_{self.session.pipettetype['labware']}"
            pipette_obj.labware = self.session.pipettetype["labware"]
            pipette_obj.save()

            logger.info(
                f"Created pipette model: {pipette_obj.name} (ID: {pipette_obj.id})"
            )
            return pipette_obj

        except Exception as e:
            logger.error(f"Error creating pipette model: {str(e)}")
            return None

    def create_multichannel_pipette_model(self, rounded_volumes: list):
        """Create a multi-channel pipette if multichannel source wells exist.

        Checks for starting-material wells with
        ``transfer_type='multichannel'``.  If any are present, selects the
        optimal multi-channel pipette for the session volumes and persists
        a second ``Pipette`` row.

        Parameters
        ----------
        rounded_volumes : list
            The rounded transfer volumes used for pipette selection.

        Returns
        -------
        Pipette or None
            The created multi-channel pipette, or ``None`` if no MC wells
            exist or creation fails.
        """
        mc_well_count = Well.objects.filter(
            otsession_id=self.session.otsessionobj,
            role="startingmaterial",
            transfer_type=Well.TransferType.MULTICHANNEL,
        ).count()

        if mc_well_count == 0:
            logger.info("No multichannel source wells — skipping MC pipette")
            return None

        logger.info(
            f"Found {mc_well_count} multichannel source well(s) — "
            "creating multi-channel pipette"
        )

        try:
            mc_pipette_type = self.get_pipette_type(
                rounded_volumes=rounded_volumes,
                channel_type="multi",
            )

            if isinstance(getattr(self.session, "equipment_catalogue", None), dict):
                rack_type = self.tiprack_for_pipette(mc_pipette_type)
                if not TipRack.objects.filter(otsession_id=self.session.otsessionobj, labware=rack_type).exists():
                    if not self.create_tiprack_model(rack_type):
                        raise ValueError("No deck slot is available for a compatible multichannel tip rack.")

            mc_pipette = Pipette()
            mc_pipette.otsession_id = self.session.otsessionobj
            mc_pipette.position = mc_pipette_type["position"]
            mc_pipette.maxvolume = mc_pipette_type["maxvolume"]
            mc_pipette.type = mc_pipette_type["type"]
            mc_pipette.name = (
                f"{mc_pipette_type['position']}_{mc_pipette_type['labware']}"
            )
            mc_pipette.labware = mc_pipette_type["labware"]
            mc_pipette.save()

            logger.info(
                f"Created multi-channel pipette: {mc_pipette.name} "
                f"(ID: {mc_pipette.id})"
            )
            return mc_pipette

        except Exception as e:
            logger.error(f"Error creating multi-channel pipette: {str(e)}")
            if isinstance(getattr(self.session, "equipment_catalogue", None), dict):
                raise
            return None

    def create_tiprack_model(self, name: str):
        """
        Creates TipRack object in the database.

        Parameters
        ----------
        name: str
            The name/type of the tiprack

        Returns
        -------
        tiprack_obj: TipRack or None
            The created tiprack object, or None if no deck slots available
        """
        try:
            index_slot = self.session.deck_manager.check_deck_slot_available()
            if not index_slot:
                logger.warning("No more deck slots available for tiprack")
                return None

            tiprack_obj = TipRack()
            tiprack_obj.otsession_id = self.session.otsessionobj
            tiprack_obj.deck_id = self.session.deckobj
            tiprack_obj.name = f"{name}_{index_slot}"
            tiprack_obj.index = index_slot
            tiprack_obj.labware = name

            # Set volume properties if available
            if name in self.tipracks_available:
                tiprack_obj.maxvolume = self.tipracks_available[name]["maxvolume"]
                tiprack_obj.minvolume = self.tipracks_available[name]["minvolume"]

            tiprack_obj.save()

            logger.info(
                f"Created tiprack model: {tiprack_obj.name} at position {index_slot}"
            )
            return tiprack_obj

        except Exception as e:
            logger.error(f"Error creating tiprack model: {str(e)}")
            return None

    def create_tip_racks(self, tiprack_type: str, number_tipracks: int = 3):
        """
        Creates multiple tipracks of the specified type.

        Parameters
        ----------
        tiprack_type: str
            The type of tiprack needed
        number_tipracks: int
            The number of tip racks to create. Default is three.

        Returns
        -------
        tipracks: list
            List of created tiprack objects
        """
        try:
            tipracks = []

            logger.info(f"Creating {number_tipracks} tipracks of type {tiprack_type}")
            for i in range(number_tipracks):
                tiprack = self.create_tiprack_model(name=tiprack_type)
                if tiprack:
                    tipracks.append(tiprack)
                else:
                    logger.warning(f"Could only create {i} tipracks (deck full)")
                    break

            return tipracks

        except Exception as e:
            logger.error(f"Error creating tip racks: {str(e)}")
            return []

    def setup_pipettes_for_session(self, volumes: list, channel_type: str = "single"):
        """
        Set up all pipettes and tipracks needed for a session.

        Parameters
        ----------
        volumes: list
            The list of volumes to be transferred
        channel_type: str
            The type of channel to use (single or multi)

        Returns
        -------
        success: bool
            True if setup was successful, False otherwise
        """
        try:
            # Select optimal tiprack and pipette
            self.session.tipracktype = self.get_tip_rack_type(rounded_volumes=volumes)
            self.session.pipettetype = self.get_pipette_type(
                rounded_volumes=volumes, channel_type=channel_type
            )

            # Create tipracks
            tipracks = self.create_tip_racks(tiprack_type=self.session.tipracktype)
            if not tipracks:
                logger.error("Failed to create any tip racks")
                return False

            # Create pipette
            pipette = self.create_pipette_model()
            if not pipette:
                logger.error("Failed to create pipette")
                return False

            logger.info(
                f"Successfully set up pipettes for session with {len(tipracks)} tipracks"
            )
            return True

        except Exception as e:
            logger.error(f"Error setting up pipettes for session: {str(e)}")
            return False
