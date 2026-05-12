package PDB_Line_Parser is
   
   type PDB_Format_Variant is (PDB, PDBx);

   type PDB_Line_Format_Kind is
     (ATOM, HETATM, CRYST1, Data, HEADER, Text_Field, PDB_END, Other);

   function PDB_Line_Format (L : String; Format : PDB_Format_Variant)
                            return PDB_Line_Format_Kind;

   -- Abstraction of the macromolecule atom:

   type PDB_Atom_Type is record
      X, Y, Z : Long_Float; -- Cartesian 3D coordinates of the atom
      Atom_Name : String (1..4);
      Alt_Pos : String (1..1);
      Chain_Id : String (1..3);
      Residue_Name : String (1..3);
      Residue_Number : Integer;
      Insertion_Code : String (1..1);
   end record;
   
   procedure Parse_PDB_Line
     (
      Line : in String;
      Atom : out PDB_Atom_Type;
      Format_Kind : in PDB_Format_Variant
     );
   
   procedure Put
     (
      X, Y, Z : in Long_Float;
      Atom_Name : in String;
      Chain_Id : in String;
      Residue_Name : in String;
      Residue_Number : in Integer;
      Insertion_Code : in String
     );

   procedure Put (Atom : in PDB_Atom_Type);

   function Is_CA_Atom (A : PDB_Atom_Type) return Boolean;

   function Is_Main_Alternative (A : PDB_Atom_Type) return Boolean;

end;
